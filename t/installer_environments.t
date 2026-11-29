use strict;
use warnings;

# Environment handling of helpers/install/installer.sh: an environment is created, updated in place
# while its definition is unchanged, and rebuilt when the definition changed; obsolete environments are
# reported or removed; --clean removes the current environments and cleans micromamba's caches.
# Runs the installer's own shell functions against a micromamba stand-in (t/stubs/micromamba).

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
for my $name (qw(die env_list env_exists env_prefix ensure_environment ensure_optional_environment yml_pin
		defined_environments remove_environment handle_legacy_environments remove_defined_environments
		clean_package_cache)) {
	$source =~ /^(\Q$name\E\(\) \{\n.*?^\}\n)/ms or BAIL_OUT("installer.sh has no function $name");
	$functions .= $1;
}
$source =~ /^(DEFINITION_STAMP=.*\n)/m or BAIL_OUT('installer.sh has no DEFINITION_STAMP');
$functions .= $1;
for my $array (qw(LEGACY_ENVS POSSIBLE_LEGACY_ENVS)) {
	$source =~ /^(\Q$array\E=\(.*?\)\n)/ms or BAIL_OUT("installer.sh has no $array");
	$functions .= $1;
}
my $header = join "\n", 'set -Eeuo pipefail', "MAMBA_E='STUB'", "MFdir='ROOT'",
	'INSTdir="${TEST_INSTDIR:-}"', 'REMOVE_LEGACY_ENVS="${TEST_REMOVE_LEGACY:-0}"', '';

my $root = tempdir(CLEANUP => 1);
$root =~ s{\\}{/}g;
my $script = "$root/functions.sh";
open my $out, '>', $script or die "Cannot write $script: $!\n";
$header =~ s/STUB/$stub/;
$header =~ s/ROOT/$root/;
print {$out} "$header$functions\n\"\$\@\"\n";
close $out;
local $ENV{MF4_TEST_MAMBA_ROOT} = "$root/mamba";

sub write_file { my ($path, $text) = @_; open my $w, '>', $path or die "$path: $!\n"; print {$w} $text; close $w; }
sub read_file { my ($path) = @_; open my $r, '<', $path or return undef; local $/; my $t = <$r>; close $r; return $t; }
sub run_function {
	unlink "$root/mamba/calls";
	my $output = `bash '$script' @_ 2>&1`;
	my $status = $? >> 8;
	my $calls = read_file("$root/mamba/calls") // '';
	my @actions = map { /^(env remove|create|install|clean)\b/ ? $1 : () } split /\n/, $calls;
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

# obsolete environments and --clean
use File::Path qw(make_path remove_tree);
my $envs = "$root/mamba/envs";
remove_tree($envs);
make_path("$envs/$_") for qw(MGTK MGTKphylo MFF MF4binners MF4_R checkm2 Rbase otherproject MF4 MF4phylo);
my $defs = "$root/defs";
make_path($defs);
write_file("$defs/MF4.yml", "name: MF4\ndependencies:\n  - samtools\n");
write_file("$defs/phylo.yml", "name: MF4phylo\ndependencies:\n  - iqtree\n");
write_file("$defs/new.yml", "name: MF4new\ndependencies:\n  - pigz\n");
local $ENV{TEST_INSTDIR} = $defs;
sub present { join ' ', grep { -d "$envs/$_" } @_ }
my @all = qw(MGTK MGTKphylo MFF MF4binners MF4_R checkm2 Rbase otherproject MF4 MF4phylo);

($status, $actions, $output) = run_function('handle_legacy_environments');
is($status, 0, 'obsolete environments are checked') or diag($output);
is($actions, '', 'without --clean or --remove-legacy-envs nothing is removed');
like($output, qr/Obsolete environment MGTKphylo was left untouched; use --clean/, 'obsolete environments are reported');
like($output, qr/Environment checkm2 may be left over from MG-TK/, 'generic MG-TK names are reported');
unlike($output, qr/otherproject|MF4phylo/, 'unrelated and current environments are not mentioned');

{
	local $ENV{TEST_REMOVE_LEGACY} = 1;
	($status, $actions, $output) = run_function('handle_legacy_environments');
	is($status, 0, 'obsolete environments are removed') or diag($output);
	is(present(@all), 'checkm2 Rbase otherproject MF4 MF4phylo',
		'MG-TK, MATAFILER3 and merged MATAFILER4 environments are removed; generic, unrelated and current ones are kept');
	like($output, qr/Environment Rbase may be left over from MG-TK; it is kept/, 'kept generic environments are still reported');
}

($status, $actions, $output) = run_function('remove_defined_environments');
is($status, 0, '--clean removes the current environments, also when a definition has none yet') or diag($output);
is(present(@all), 'checkm2 Rbase otherproject', '--clean removes exactly the environments the definitions name');

{
	local $ENV{MF4_TEST_MAMBA_FAIL} = 'list';
	for my $function (qw(handle_legacy_environments remove_defined_environments)) {
		($status, $actions, $output) = run_function($function);
		isnt($status, 0, "$function stops when micromamba cannot list environments");
		like($output, qr/Unable to list micromamba environments/, "$function says why it stopped");
	}
	($status, $actions, $output) = run_function('ensure_environment', 'MF4', "$defs/MF4.yml");
	isnt($status, 0, 'ensure_environment stops when micromamba cannot list environments');
	is($actions, '', 'nothing is created or removed without an environment listing');
}

($status, $actions) = run_function('clean_package_cache');
is($actions, 'clean', '--clean runs micromamba clean');
like(read_file("$root/mamba/calls"), qr/^clean --all --trash --yes$/m,
	'micromamba clean removes unused packages, tarballs and trash files');
{
	local $ENV{TEST_INSTDIR} = $installDir;
	$ENV{TEST_INSTDIR} =~ s{\\}{/}g;
	my @defined = split /\n/, `bash '$script' defined_environments`;
	ok(scalar(grep { $_ eq 'MF4' } @defined), "the repository's definitions name the MF4 environment");
	my %legacy = map { $_ => 1 } map { split ' ' } (`bash -c 'source "$script" true; echo "\${LEGACY_ENVS[*]} \${POSSIBLE_LEGACY_ENVS[*]}"'`);
	ok($legacy{MGTK} && $legacy{MF4binners} && $legacy{checkm2}, 'the obsolete environment lists are read');
	is(join(' ', grep { $legacy{$_} } @defined), '', 'no current environment is listed as obsolete');
}

done_testing();
