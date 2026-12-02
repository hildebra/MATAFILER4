use strict;
use warnings;

use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use lib File::Spec->catdir($Bin, '..');
use lib File::Spec->catdir($Bin, 'lib');
use MFTestConfig;
use Test::More;

use Mods::TamocFunc;

plan skip_all => 'needs which and a POSIX shell' unless `which perl 2>/dev/null`;

my $tmp = tempdir(CLEANUP => 1);

# getProgPaths values as -checkInstall sees them: a plain command, or an env: activation line plus command
my %paths = (
	present      => 'perl',
	missing      => 'mf4_no_such_tool_x',
	envMissing   => "echo micromamba activate MF4no_such_env >&2\nmf4_no_such_tool_x",
	envPresent   => "true micromamba activate MF4x\nperl",
);
no warnings 'redefine';
local *Mods::TamocFunc::getProgPaths = sub { return $paths{$_[0]} };
use warnings 'redefine';

# runs checkProg with STDOUT and the children's STDERR (fd 2) captured
sub check {
	my @args = @_;
	my $err = File::Spec->catfile($tmp, 'stderr.txt');
	my $out = '';
	open my $saveErr, '>&', \*STDERR or die "dup STDERR: $!";
	open STDERR, '>', $err or die "redirect STDERR: $!";
	my ($ret, $died);
	{
		open my $o, '>', \$out or die;
		local *STDOUT = $o;
		$ret = eval { &Mods::TamocFunc::checkProg(@args) }; # & skips the ($$$;$) prototype
		$died = $@;
	}
	open STDERR, '>&', $saveErr or die "restore STDERR: $!";
	open my $e, '<', $err or die; local $/; my $errText = <$e> // ''; close $e;
	return ($ret, $died, $out, $errText);
}

my ($ret, $died, $out, $err) = check('present tool', 'present', 0);
is($ret, 1, 'a present tool passes');
like($out, qr/Present and excecutable/, 'and is reported as present');

($ret, $died) = check('missing tool', 'missing', 0);
like($died, qr/Fatal: Could not excectute: mf4_no_such_tool_x/, 'a missing required tool stops the check');

($ret, $died, $out, $err) = check('GenomeFace genome binner', 'envMissing', 0, 'needed only for -Binner 4');
is($died, '', 'a missing optional tool does not stop the check');
is($ret, 0, 'and checkProg returns 0');
like($out, qr/WARNING: not installed\. Optional, needed only for -Binner 4/, 'the warning says how to get it');
is($err, '', 'the failed activation and which print nothing to stderr');

($ret, $died, $out) = check('optional present', 'envPresent', 0, 'install hint');
is($ret, 1, 'an installed optional tool in its environment passes');
like($out, qr/Present and excecutable/, 'and is reported as present');

# tool versions for the database check come from conda-meta records, without starting the tool
{
	my $root = File::Spec->catdir($tmp, 'mamba');
	for my $f ('envs/MF4/conda-meta/motus-4.1.0-pyhdfd78af_0.json',
			'envs/MF4checkm2/conda-meta/checkm2-1.1.0-pyh7e72e81_1.json',
			'envs/MF4checkm2/conda-meta/checkm2-extra-2.0-0.json') {
		my $path = "$root/$f";
		(my $dir = $path) =~ s{/[^/]+$}{};
		system('mkdir', '-p', $dir) == 0 or die;
		open my $fh, '>', $path or die; close $fh;
	}
	my $act = "eval \"\$(micromamba shell hook -s bash)\";if [[ \$CONDA_DEFAULT_ENV != MF4checkm2 ]]; then micromamba activate MF4checkm2; fi\ncheckm2";
	local $ENV{CONDA_PREFIX} = "$root/envs/MF4";
	local $ENV{MAMBA_ROOT_PREFIX} = $root;
	is(Mods::TamocFunc::condaPkgVersion($act, 'checkm2'), '1.1.0', 'version of a tool in the environment its entry activates');
	is(Mods::TamocFunc::condaPkgVersion('motus', 'motus'), '4.1.0', 'version of a tool in the active environment');
	is(Mods::TamocFunc::condaPkgVersion('gtdbtk', 'gtdbtk'), undef, 'no record: undef (the check falls back to --version)');
	delete local $ENV{MAMBA_ROOT_PREFIX};
	is(Mods::TamocFunc::condaPkgVersion($act, 'checkm2'), '1.1.0', 'without MAMBA_ROOT_PREFIX, found next to the active environment');
}

done_testing();
