use strict;
use warnings;

# Environment handling of helpers/install/installer.sh: an environment is created, updated in place
# while its definition is unchanged, and rebuilt when the definition changed. Runs the installer's own
# shell functions against a micromamba stand-in (t/stubs/micromamba).

use Digest::SHA qw(sha256_hex);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

my $installer = File::Spec->catfile($Bin, '..', 'helpers', 'install', 'installer.sh');
my $stub = File::Spec->catfile($Bin, 'stubs', 'micromamba');
$stub =~ s{\\}{/}g;

plan skip_all => 'bash is not available' if system('bash', '-c', 'command -v sha256sum >/dev/null') != 0;

open my $fh, '<', $installer or die "Cannot read $installer: $!\n";
my $source = do { local $/; <$fh> };
close $fh;
my $functions = '';
for my $name (qw(die env_exists env_prefix ensure_environment ensure_optional_environment yml_pin)) {
	$source =~ /^(\Q$name\E\(\) \{\n.*?^\}\n)/ms or BAIL_OUT("installer.sh has no function $name");
	$functions .= $1;
}
$source =~ /^(DEFINITION_STAMP=.*\n)/m or BAIL_OUT('installer.sh has no DEFINITION_STAMP');
$functions .= $1;

my $root = tempdir(CLEANUP => 1);
$root =~ s{\\}{/}g;
my $script = "$root/functions.sh";
open my $out, '>', $script or die "Cannot write $script: $!\n";
print {$out} "set -Eeuo pipefail\nMAMBA_E='$stub'\nMFdir='$root'\n$functions\n\"\$\@\"\n";
close $out;
local $ENV{MF4_TEST_MAMBA_ROOT} = "$root/mamba";

sub write_file { my ($path, $text) = @_; open my $w, '>', $path or die "$path: $!\n"; print {$w} $text; close $w; }
sub read_file { my ($path) = @_; open my $r, '<', $path or return undef; local $/; my $t = <$r>; close $r; return $t; }
sub run_function {
	unlink "$root/mamba/calls";
	my $output = `bash '$script' @_ 2>&1`;
	my $status = $? >> 8;
	my $calls = read_file("$root/mamba/calls") // '';
	my @actions = map { /^(env remove|create|install)\b/ ? $1 : () } split /\n/, $calls;
	return ($status, "@actions", $output);
}

my $definition = "$root/MF4.yml";
my $stamp = "$root/mamba/envs/MF4/.mf4-definition.sha256";
write_file($definition, "name: MF4\ndependencies:\n  - samtools=1.24\n");

my ($status, $actions, $output) = run_function('ensure_environment', 'MF4', $definition);
is($status, 0, 'a new environment is created') or diag($output);
is($actions, 'create', 'creating runs micromamba create only');
is(read_file($stamp), sha256_hex(read_file($definition)) . "\n", 'the environment records the checksum of its definition');

($status, $actions, $output) = run_function('ensure_environment', 'MF4', $definition);
is($status, 0, 'an unchanged environment is updated') or diag($output);
is($actions, 'install', 'an unchanged definition updates in place');

write_file($definition, "name: MF4\ndependencies:\n  - samtools=1.25\n");
($status, $actions, $output) = run_function('ensure_environment', 'MF4', $definition);
is($status, 0, 'a changed definition rebuilds the environment') or diag($output);
is($actions, 'env remove create', 'a changed definition removes and recreates the environment');
like($output, qr/Rebuilding MF4 environment/, 'the rebuild is announced');
is(read_file($stamp), sha256_hex(read_file($definition)) . "\n", 'the rebuilt environment records the new checksum');

unlink $stamp;
($status, $actions) = run_function('ensure_environment', 'MF4', $definition);
is($actions, 'env remove create', 'an environment without a recorded checksum (older installer) is rebuilt');

my $optional = "$root/GF.yml";
write_file($optional, "name: GF
dependencies:
  - genomeface
");
($status, $actions) = run_function('ensure_optional_environment', 'GF', $optional);
is($actions, 'create', 'an optional environment is created like any other');
unlink "$root/mamba/envs/GF/.mf4-definition.sha256";
write_file($optional, "name: GF
dependencies:
  - genomeface
  - cuda-version=11.7
");
($status, $actions) = run_function('ensure_optional_environment', 'GF', $optional);
is($actions, 'install', 'a changed optional environment is updated in place, never removed first');
{
	local $ENV{MF4_TEST_MAMBA_FAIL} = 'install';
	($status, $actions, $output) = run_function('ensure_optional_environment', 'GF', $optional);
	is($status, 0, 'a failed optional environment does not stop the installer');
	ok(-d "$root/mamba/envs/GF", 'a failed update keeps the existing optional environment');
}

{
	local $ENV{MF4_TEST_MAMBA_FAIL} = 'create';
	($status, $actions, $output) = run_function('ensure_environment', 'MF4new', $definition);
	isnt($status, 0, 'a failed create fails the step');
	like($output, qr/micromamba create failed for MF4new/, 'the failure names the environment');
	ok(!-e "$root/mamba/envs/MF4new/.mf4-definition.sha256", 'a failed create records no checksum');
}

my $pins = "$root/pins.yml";
write_file($pins, join '', map { "$_\n" } 'dependencies:', '  - checkm2 = 1.0.2',
	'  - bioconda::metaphlan=4.2.6', '  - scgbinner==1.0.5', '  - motus=4.1.0 # comment',
	'  - metabat2>=2.18', '  - pip');
my %expected = (checkm2 => '1.0.2', metaphlan => '4.2.6', scgbinner => '1.0.5', motus => '4.1.0',
	metabat2 => '', pip => '', absent => '');
for my $package (sort keys %expected) {
	my ($pin) = `bash '$script' yml_pin '$pins' $package`;
	chomp($pin //= '');
	is($pin, $expected{$package}, "yml_pin reads the pinned version of $package");
}

my $installDir = File::Spec->catdir($Bin, '..', 'helpers', 'install');
for my $check (['checkm2.yml', 'checkm2'], ['checkm2.yml', 'metaphlan'], ['MF4.yml', 'motus']) {
	my ($file, $package) = @$check;
	my $path = File::Spec->catfile($installDir, $file);
	$path =~ s{\\}{/}g;
	my ($pin) = `bash '$script' yml_pin '$path' $package`;
	chomp($pin //= '');
	like($pin, qr/^\d+(?:\.\d+)+$/, "$file pins $package, which the installer's database markers need");
}

done_testing();
