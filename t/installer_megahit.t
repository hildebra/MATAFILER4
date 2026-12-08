use strict;
use warnings;

# helpers/install/installer.sh builds MEGAHIT from source into MF4 (ensure_megahit): the new build replaces
# the Bioconda package's files only after it passed MEGAHIT's own test, a marker tells whether the build is
# still the installed one, and no failure stops the installer or damages the MEGAHIT that is there.
# Runs the installer's own shell functions against stand-ins for micromamba, curl and cmake.

use Digest::SHA;
use File::Path qw(make_path remove_tree);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

my $installer = File::Spec->catfile($Bin, '..', 'helpers', 'install', 'installer.sh');
my $stub = File::Spec->catfile($Bin, 'stubs', 'micromamba');
$stub =~ s{\\}{/}g;

plan skip_all => 'bash is not available' if system('bash', '-c', 'true') != 0;
plan skip_all => 'tar and sha256sum are needed'
	if system('bash', '-c', 'command -v tar >/dev/null && command -v sha256sum >/dev/null') != 0;

sub write_file { my ($path, $text) = @_; open my $w, '>', $path or die "$path: $!\n"; binmode $w; print {$w} $text; close $w; }
sub read_file { my ($path) = @_; open my $r, '<', $path or return undef; local $/; my $t = <$r>; close $r; return $t; }

open my $fh, '<', $installer or die "Cannot read $installer: $!\n";
my $source = do { local $/; <$fh> };
close $fh;
my $functions = '';
for my $name (qw(retry_command megahit_core_checksum megahit_build ensure_megahit)) {
	$source =~ /^(\Q$name\E\(\) \{\n.*?^\}\n)/ms or BAIL_OUT("installer.sh has no function $name");
	$functions .= $1;
}
for my $variable (qw(MEGAHIT_TAG MEGAHIT_SHA256 MEGAHIT_FILES)) {
	$source =~ /^(\Q$variable\E=.*\n)/m or BAIL_OUT("installer.sh has no $variable");
	$functions .= $1;
}
my ($tag) = $source =~ /^MEGAHIT_TAG="([^"]+)"/m;
like($source =~ /^MEGAHIT_SHA256="([^"]*)"/m ? $1 : '', qr/^[0-9a-f]{64}$/, 'the installer pins a SHA-256 checksum for the MEGAHIT source');

my $root = tempdir(CLEANUP => 1);
$root =~ s{\\}{/}g;
my $prefix = "$root/mamba/envs/MF4";
my $tools = "$root/tools";
make_path("$root/tmp", $tools, "$root/pkgs");

# the "release source": extracting it with --strip-components=1 must give src/CMakeLists.txt
make_path("$root/source/megahit-$tag");
write_file("$root/source/megahit-$tag/CMakeLists.txt", "project(megahit)\n");
my $tarball = "$root/megahit.tar.gz";
is(system('tar', '-czf', $tarball, '-C', "$root/source", "megahit-$tag"), 0, 'the test source archive is written');
my $sha = Digest::SHA->new(256)->addfile($tarball, 'b')->hexdigest;

# curl: writes the test archive to the -o path
write_file("$tools/curl", <<'EOS');
#!/usr/bin/env bash
echo "$*" >> "$MF4_TEST_ROOT/curl.calls"
[[ -z "${MF4_TEST_CURL_FAIL:-}" ]] || exit 22
out=""
while (($#)); do
	if [[ "$1" == "-o" ]]; then out=$2; shift; fi
	shift
done
cp "$MF4_TEST_TARBALL" "$out"
EOS
# cmake: configure records the install prefix, --install writes a "MEGAHIT" there whose --test result is set
# by MF4_TEST_SELFTEST
write_file("$tools/cmake", <<'EOS');
#!/usr/bin/env bash
echo "$*" >> "$MF4_TEST_ROOT/cmake.calls"
if [[ "$1" == "-S" ]]; then
	[[ -s "$2/CMakeLists.txt" ]] || { echo "no CMakeLists.txt in $2"; exit 1; }
	mkdir -p "$4"
	for arg in "$@"; do
		[[ "$arg" == -DCMAKE_INSTALL_PREFIX=* ]] && printf '%s\n' "${arg#*=}" > "$4/prefix"
	done
	exit 0
elif [[ "$1" == "--build" ]]; then
	[[ "${MF4_TEST_CMAKE_FAIL:-}" != build ]] || { echo "compile error"; exit 2; }
	[[ -s "$2/prefix" ]]
elif [[ "$1" == "--install" ]]; then
	inst="$(<"$2/prefix")"
	mkdir -p "$inst/bin" "$inst/share/megahit/test_data"
	printf '#!/usr/bin/env bash\necho "$*" >> "$MF4_TEST_ROOT/megahit.calls"\nexit "${MF4_TEST_SELFTEST:-0}"\n' > "$inst/bin/megahit"
	chmod +x "$inst/bin/megahit"
	for core in megahit_core megahit_core_popcnt megahit_core_no_hw_accel; do
		echo "source build of $core" > "$inst/bin/$core"
	done
	ln -s megahit_core_no_hw_accel "$inst/bin/megahit_toolkit"
	echo ">r4" > "$inst/share/megahit/test_data/r4.fa"
else
	echo "cmake stand-in: unsupported call $*"; exit 1
fi
EOS
chmod 0755, "$tools/curl", "$tools/cmake";

my $script = "$root/functions.sh";
# "sleep" is a function here so that retries after a failed download do not wait
write_file($script, join("\n", 'set -Eeuo pipefail', "MAMBA_E='$stub'", "MFdir='$root'", 'sleep() { :; }', '')
	. $functions . "MEGAHIT_SHA256=\"\${TEST_SHA256}\"\n\"\$\@\"\n");

local $ENV{MF4_TEST_MAMBA_ROOT} = "$root/mamba";
local $ENV{MF4_TEST_ROOT} = $root;
local $ENV{MF4_TEST_TARBALL} = $tarball;
local $ENV{TEST_SHA256} = $sha;
local $ENV{TMPDIR} = "$root/tmp";
local $ENV{PATH} = "$tools:$ENV{PATH}";

sub run_ensure {
	unlink "$root/curl.calls", "$root/cmake.calls", "$root/megahit.calls";
	my $output = `bash '$script' ensure_megahit 2>&1`;
	return ($? >> 8, $output);
}
# MF4 with the files of the Bioconda package; megahit_core is a hard link into the "package cache"
my $hardLinked = 0;
sub bioconda_megahit {
	remove_tree($prefix);
	make_path("$prefix/bin", "$prefix/share/megahit/test_data");
	write_file("$prefix/bin/$_", "bioconda $_\n") for qw(megahit megahit_core_popcnt megahit_core_no_hw_accel megahit_toolkit);
	write_file("$root/pkgs/megahit_core", "bioconda megahit_core\n");
	unlink "$prefix/bin/megahit_core";
	$hardLinked = link("$root/pkgs/megahit_core", "$prefix/bin/megahit_core") ? 1 : 0;
	write_file("$prefix/bin/megahit_core", "bioconda megahit_core\n") unless $hardLinked;
	write_file("$prefix/share/megahit/test_data/old.fa", ">old\n");
}
my $marker = "$prefix/share/mf4-megahit-build";
my $log = "$root/.install_megahit.log";

my ($status, $output) = run_ensure();
is($status, 0, 'without an MF4 environment the installer goes on') or diag($output);
like($output, qr/WARNING: the MF4 environment could not be located/, 'and says that MEGAHIT was not built');

bioconda_megahit();
($status, $output) = run_ensure();
is($status, 0, 'MEGAHIT is built in a new MF4') or diag($output);
like($output, qr/Installed MEGAHIT \Q$tag\E in MF4/, 'the build is reported');
is(read_file("$prefix/bin/megahit_core"), "source build of megahit_core\n", 'megahit_core is the source build');
is(read_file("$prefix/bin/megahit_core_popcnt"), "source build of megahit_core_popcnt\n", 'so are the other megahit_core variants');
ok(-x "$prefix/bin/megahit", 'the megahit wrapper is installed and executable');
ok(-l "$prefix/bin/megahit_toolkit", 'megahit_toolkit stays the symbolic link of the build');
ok(-e "$prefix/share/megahit/test_data/r4.fa" && !-e "$prefix/share/megahit/test_data/old.fa",
	'the test data are those of the new release');
SKIP: {
	skip 'this file system has no hard links', 1 unless $hardLinked;
	is(read_file("$root/pkgs/megahit_core"), "bioconda megahit_core\n",
		'the hard-linked file in the package cache is not written into');
}
my $coreSha = Digest::SHA->new(256)->addfile("$prefix/bin/megahit_core", 'b')->hexdigest;
is(read_file($marker), "$tag $coreSha\n", 'the marker holds the release and the checksum of megahit_core');
like(read_file("$root/megahit.calls") // '', qr/--test/, "the new build ran MEGAHIT's own test before it was installed");
like(read_file("$root/cmake.calls"), qr/^-S \S+\/src -B \S+\/build .*-DCMAKE_PREFIX_PATH=\Q$prefix\E/m,
	'cmake is pointed at the libraries of MF4');
ok(!-e $log, 'a successful build leaves no log');
is_deeply([glob("$root/tmp/mf4-megahit.*")], [], 'the build directory is removed');

($status, $output) = run_ensure();
is($status, 0, 'a second installer run succeeds') or diag($output);
like($output, qr/Verified MEGAHIT \Q$tag\E \(built from source\) in MF4/, 'the installed build is recognised');
ok(!-e "$root/curl.calls" && !-e "$root/cmake.calls", 'and nothing is downloaded or built again');

# a package update put the Bioconda megahit_core back
unlink "$prefix/bin/megahit_core";
write_file("$prefix/bin/megahit_core", "bioconda megahit_core\n");
($status, $output) = run_ensure();
like($output, qr/Installed MEGAHIT \Q$tag\E in MF4/, 'an overwritten build is made again');
is(read_file("$prefix/bin/megahit_core"), "source build of megahit_core\n", 'and installed again');

# failures: the installer goes on, and the MEGAHIT that is there stays
my %failure = (
	'a failed download' => [{ MF4_TEST_CURL_FAIL => 1 }, qr/MEGAHIT source download failed after 3 attempts/],
	'a source archive with another checksum' => [{ TEST_SHA256 => '0' x 64 }, qr/does not have the expected checksum/],
	'a compile error' => [{ MF4_TEST_CMAKE_FAIL => 'build' }, qr/compile error/],
	"a failed MEGAHIT test" => [{ MF4_TEST_SELFTEST => 1 }, qr/Testing the new MEGAHIT build/],
);
for my $case (sort keys %failure) {
	my ($environment, $logged) = @{ $failure{$case} };
	bioconda_megahit();
	local @ENV{ keys %$environment } = values %$environment;
	($status, $output) = run_ensure();
	is($status, 0, "$case does not stop the installer") or diag($output);
	like($output, qr/WARNING: MEGAHIT \Q$tag\E could not be built; MF4 keeps the MEGAHIT it has/, "$case is reported");
	like($output, $logged, "$case: the warning shows the end of the log");
	ok(-s $log, "$case: the log is kept");
	is(read_file("$prefix/bin/megahit_core"), "bioconda megahit_core\n", "$case: megahit_core is untouched");
	is(read_file("$prefix/bin/megahit"), "bioconda megahit\n", "$case: the megahit wrapper is untouched");
	ok(!-e $marker, "$case: no marker is written");
	is_deeply([glob("$root/tmp/mf4-megahit.*")], [], "$case: the build directory is removed");
}

# the build tools ensure_megahit runs come from MF4.yml
my $definition = read_file(File::Spec->catfile($Bin, '..', 'helpers', 'install', 'MF4.yml'));
for my $package (qw(megahit cxx-compiler cmake make zlib)) {
	like($definition, qr/^\s*-\s*\Q$package\E\s*(?:[<>=].*)?$/m, "MF4.yml lists $package");
}

done_testing();
