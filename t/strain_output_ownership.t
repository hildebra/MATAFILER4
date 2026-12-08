use strict;
use warnings;

# A first strain run (-onlySubmit 0) clears its output directory for the
# rebuild. strain_within.pl's assertSafeWorkflowRemoval refuses to clear a
# custom -outD it does not own. MGS.pl's launcher job creates within_phylo with
# mkdir -p before strain_within.pl starts, so the folder existed without the
# ownership marker and every first run stopped with "Refusing to remove unowned
# custom output directory". Both helpers are extracted from the scripts and run
# on real directories; the launcher lines run in sh with a stand-in strain script.

use Cwd qw(abs_path getcwd);
use File::Path qw(make_path);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

my $root = File::Spec->rel2abs("$Bin/..");
my $tmp = tempdir('strain-ownership-XXXXXX', TMPDIR => 1, CLEANUP => 1);

sub slurp {
	open my $fh, '<', $_[0] or die "$_[0]: $!";
	local $/;
	return <$fh>;
}
sub write_file {
	my ($path, $text) = @_;
	open my $fh, '>', $path or die "$path: $!";
	print {$fh} $text;
	close $fh or die "$path: $!";
}
sub isolate_sub {
	my ($file, $name) = @_;
	my ($sub) = slurp($file) =~ /(^sub \Q$name\E \{.*?^\})/ms;
	BAIL_OUT("cannot isolate $name in $file") unless defined $sub;
	return $sub;
}

my $strainScript = "$root/secScripts/MGS/strain_within.pl";
my $mgsScript = "$root/secScripts/MGS.pl";
my $code = join("\n",
	isolate_sub($strainScript, 'assertSafeWorkflowRemoval'),
	isolate_sub($mgsScript, '_shell_quote'),
	isolate_sub($mgsScript, '_strain_launcher_command'),
	'1;');
eval $code or BAIL_OUT("cannot load the helpers: $@");

sub removal_error {
	my ($target, $default, @protected) = @_;
	return eval { assertSafeWorkflowRemoval($target, $default, @protected); 1 } ? '' : $@;
}

my $marker = '.matafiler-strain-workdir';

# --- assertSafeWorkflowRemoval ---------------------------------------------
is(removal_error("$tmp/absent", ''), '', 'an absent output directory needs no check');

my $empty = "$tmp/empty/within_phylo";
make_path($empty);
is(removal_error($empty, ''), '', 'an empty custom output directory may be cleared');

my $foreign = "$tmp/foreign/within_phylo";
make_path($foreign);
write_file("$foreign/keep.txt", "not strain output\n");
like(removal_error($foreign, ''), qr/Refusing to remove unowned custom output directory/,
	'a custom directory with content and no marker is refused');
ok(-e "$foreign/keep.txt", 'and its content is untouched');

write_file("$foreign/$marker", "strain_within\t1.69\n");
is(removal_error($foreign, ''), '', 'the same directory with the ownership marker may be cleared');

my $default = "$tmp/default/intra_phylo";
make_path($default);
write_file("$default/old.txt", "earlier output\n");
is(removal_error($default, $default), '', 'the default output directory needs no marker');

my $protectedEmpty = "$tmp/protected";
make_path($protectedEmpty);
like(removal_error($protectedEmpty, '', $protectedEmpty),
	qr/contains protected path/, 'an empty directory that is a protected path is still refused');

# --- MGS.pl strain launcher --------------------------------------------------
my $stub = "$tmp/strain_stub.pl";
write_file($stub, <<'EOF');
#!/usr/bin/env perl
use strict; use warnings;
my %arg = @ARGV;
open my $fh, '>', $ENV{STUB_LOG} or die "$ENV{STUB_LOG}: $!";
print {$fh} 'marker=', (-f "$arg{-outD}/.matafiler-strain-workdir" ? 1 : 0), "\n";
print {$fh} 'args=', join('|', @ARGV), "\n";
close $fh or die;
EOF

sub run_launcher {
	my ($outD, @arguments) = @_;
	my $cmd = _strain_launcher_command($outD, "$^X "._shell_quote($stub), @arguments);
	my $job = "$tmp/strainMGS.sh";
	write_file($job, "set -e\n$cmd");
	local $ENV{STUB_LOG} = "$tmp/stub.log";
	unlink $ENV{STUB_LOG};
	my $status = system('sh', $job);
	return ($status >> 8, -e $ENV{STUB_LOG} ? slurp($ENV{STUB_LOG}) : '');
}

SKIP: {
	skip 'no POSIX sh to run the launcher lines', 8 if system('sh', '-c', 'exit 0') != 0;

	# A path with a space and a quote: every controlled argument stays one word.
	my $fresh = "$tmp/GC run's/Bin_SC/within_phylo/";
	my ($status, $log) = run_launcher($fresh, '-outD', $fresh, '-onlySubmit', 0);
	is($status, 0, 'the launcher lines run');
	ok(-d $fresh, 'the launcher creates within_phylo');
	ok(-f "$fresh/$marker", 'and marks it as strain output');
	like($log, qr/^marker=1$/m, 'the marker is there when strain_within.pl starts');
	like($log, qr/^args=-outD\|\Q$fresh\E\|-onlySubmit\|0$/m,
		'the arguments reach strain_within.pl unchanged');
	is(removal_error($fresh, ''), '', 'a first run may clear the fresh within_phylo');

	# A folder left by an earlier attempt that stopped before marking it.
	my $leftover = "$tmp/leftover/within_phylo/";
	make_path("$leftover/LOGandSUB");
	write_file("$leftover/LOGandSUB/old.log", "earlier attempt\n");
	like(removal_error($leftover, ''), qr/Refusing to remove unowned/,
		'an unmarked folder from an earlier attempt is refused on its own');
	run_launcher($leftover, '-outD', $leftover);
	is(removal_error($leftover, ''), '', 'after the launcher marked it, the rerun may clear it');
}

done_testing();
