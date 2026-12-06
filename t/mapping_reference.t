use strict;
use warnings;

use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";
use Test::More;

use Mods::MappingReference qw(
	reference_dictionary alignment_dictionary dictionary_differences
	read_reference_stamp write_reference_stamp mapping_reference_state
);

my $tmp = tempdir(CLEANUP => 1);

sub write_file {
	my ($path, $contents) = @_;
	open my $fh, '>', $path or die "Cannot write $path: $!";
	print {$fh} $contents;
	close $fh or die "Cannot write $path: $!";
}

sub read_file {
	my ($path) = @_;
	open my $fh, '<', $path or die "Cannot read $path: $!";
	local $/;
	return scalar <$fh>;
}

sub fasta_text {
	my (@records) = @_;
	my $text = '';
	for my $record (@records) {
		my ($name, $length) = @{$record};
		(my $sequence = 'ACGT' x (int($length / 4) + 1)) =~ s/^(.{$length}).*/$1/s;
		$sequence =~ s/(.{1,80})/$1\n/g;
		$text .= ">$name description\n$sequence";
	}
	return $text;
}

sub header_text {
	my (@records) = @_;
	return "\@HD\tVN:1.6\tSO:coordinate\n"
		.join('', map { "\@SQ\tSN:$_->[0]\tLN:$_->[1]\n" } @records)
		."\@PG\tID:minibwa\n";
}

sub samtools_calls {
	my ($log) = @_;
	return 0 unless -e $log;
	my @lines = split /\n/, read_file($log);
	return scalar @lines;
}

# The two co-assemblies of group 22BR806: the CRAMs carry the old dictionary,
# scaffolds.fasta.filt now holds the rebuilt assembly with the same prefix.
my @oldAssembly = (
	['sMUCO44s2M12__C1_L=560=', 560], ['sMUCO44s2M12__C2_L=608=', 608],
	['sMUCO44s2M12__C3_L=1144=', 1144], ['sMUCO44s2M12__C4_L=924=', 924],
);
my @newAssembly = (
	['sMUCO44s2M12__C1_L=608=', 608], ['sMUCO44s2M12__C2_L=1144=', 1144],
	['sMUCO44s2M12__C3_L=924=', 924], ['sMUCO44s2M12__C4_L=1511=', 1511],
);

my $samtoolsLog = File::Spec->catfile($tmp, 'samtools.log');
my $samtools = File::Spec->catfile($tmp, 'fake-samtools');
write_file($samtools, <<"FAKE");
#!/usr/bin/env perl
use strict;
use warnings;
open my \$log, '>>', '$samtoolsLog' or die \$!;
print {\$log} "\@ARGV\\n";
close \$log;
exit 1 if \$ENV{MF4_FAKE_SAMTOOLS_FAIL};
die "unsupported fake samtools invocation: \@ARGV\\n"
	unless \@ARGV == 3 && \$ARGV[0] eq 'view' && \$ARGV[1] eq '-H';
open my \$in, '<', \$ARGV[2] or die \$!;
print while <\$in>;
FAKE
chmod 0755, $samtools or die $!;

subtest 'reference dictionary' => sub {
	my $fasta = File::Spec->catfile($tmp, 'plain.fa');
	write_file($fasta, fasta_text(@newAssembly));
	my $dictionary = reference_dictionary($fasta);
	is_deeply($dictionary->{order}, [map { $_->[0] } @newAssembly],
		'names come from the FASTA headers in file order, without descriptions');
	is($dictionary->{length}{'sMUCO44s2M12__C4_L=1511='}, 1511,
		'lengths count the bases of wrapped sequence lines');
	ok(!-e "$fasta.fai", 'reading the FASTA writes no index next to the shared assembly');

	my $indexed = File::Spec->catfile($tmp, 'indexed.fa');
	write_file($indexed, fasta_text(['contig', 10]));
	write_file("$indexed.fai", "from_index\t77\t0\t0\t0\n");
	utime 1_000_000, 1_000_000, $indexed or die $!;
	utime 1_000_100, 1_000_100, "$indexed.fai" or die $!;
	is_deeply(reference_dictionary($indexed)->{length}, { from_index => 77 },
		'a .fai at least as new as the FASTA is used');

	my $stale = File::Spec->catfile($tmp, 'stale.fa');
	write_file($stale, fasta_text(['current', 12]));
	write_file("$stale.fai", "previous\t5\t0\t0\t0\n");
	utime 1_000_100, 1_000_100, $stale or die $!;
	utime 1_000_000, 1_000_000, "$stale.fai" or die $!;
	is_deeply(reference_dictionary($stale)->{length}, { current => 12 },
		'a .fai older than the FASTA is ignored');

	my $duplicate = File::Spec->catfile($tmp, 'duplicate.fa');
	write_file($duplicate, fasta_text(['same', 4], ['same', 8]));
	ok(!eval { reference_dictionary($duplicate); 1 }, 'duplicate FASTA names are rejected');
	like($@, qr/Duplicate sequence name 'same'/, 'the duplicate name is reported');
};

subtest 'alignment dictionary and differences' => sub {
	my $header = File::Spec->catfile($tmp, 'old.cram');
	write_file($header, header_text(@oldAssembly));
	my ($old, $error) = alignment_dictionary($header, $samtools);
	ok($old, 'a CRAM header is read with samtools view -H') or diag $error;
	is_deeply($old->{order}, [map { $_->[0] } @oldAssembly], '@SQ lines keep their order');

	my $fasta = File::Spec->catfile($tmp, 'compare.fa');
	write_file($fasta, fasta_text(@newAssembly));
	my $new = reference_dictionary($fasta);
	is_deeply([dictionary_differences($new, $new)], [], 'identical dictionaries have no differences');
	my @differences = dictionary_differences($new, $old, 5);
	is($differences[0], "contig 'sMUCO44s2M12__C1_L=560=' of the mapping is not in the assembly",
		'a contig of the old assembly is named as absent from the current assembly');

	my ($short) = alignment_dictionary(_header('short.cram', [$newAssembly[0][0], 600], @newAssembly[1 .. 3]), $samtools);
	is_deeply([dictionary_differences($new, $short)],
		["contig 'sMUCO44s2M12__C1_L=608=' has 600 bp in the mapping but 608 bp in the assembly"],
		'a length difference names both lengths');

	my ($subset) = alignment_dictionary(_header('subset.cram', @newAssembly[0 .. 2]), $samtools);
	is_deeply([dictionary_differences($new, $subset)],
		["assembly contig 'sMUCO44s2M12__C4_L=1511=' is not in the mapping",
			'the mapping has 3 sequences, the assembly 4'],
		'an assembly contig missing from the mapping is reported with both counts');

	my ($none, $noneError) = alignment_dictionary(_header('empty.cram'), $samtools);
	ok(!$none, 'a header without @SQ lines is not a dictionary');
	like($noneError, qr/no sequence dictionary/, 'the empty dictionary is explained');
	my ($dup, $dupError) = alignment_dictionary(_header('dup.cram', ['x', 1], ['x', 1]), $samtools);
	ok(!$dup, 'duplicate @SQ names are rejected');
	like($dupError, qr/duplicate sequence name 'x'/, 'the duplicate @SQ name is reported');
};

sub _header {
	my ($name, @records) = @_;
	my $path = File::Spec->catfile($tmp, $name);
	write_file($path, header_text(@records));
	return $path;
}

subtest 'reference stamps' => sub {
	my $fasta = File::Spec->catfile($tmp, 'stamped.fa');
	write_file($fasta, fasta_text(@newAssembly));
	my $stamp = File::Spec->catfile($tmp, 'sample-smd.reference.stat');
	write_file($stamp, "123 456\n");
	is_deeply(read_reference_stamp($stamp), { size => 123, mtime => 456, verified => 0 },
		'a stamp written by the mapping job is read as unverified');
	write_file($stamp, "123\\t456\n");
	is_deeply(read_reference_stamp($stamp), { size => 123, mtime => 456, verified => 0 },
		'the literal "\t" of one earlier release is accepted');
	write_reference_stamp($stamp, $fasta, 4);
	my @fastaStat = stat($fasta);
	is(read_file($stamp), "$fastaStat[7] $fastaStat[9]\nverified\t4\n",
		'a verified stamp keeps the first-line format and adds the verified line');
	is(read_reference_stamp($stamp)->{verified}, 1, 'the verified line is recognised');
	write_file($stamp, "not a stamp\n");
	is(read_reference_stamp($stamp), undef, 'a malformed stamp is ignored');
};

subtest 'mapping state: the 22BR806 case' => sub {
	my $dir = File::Spec->catdir($tmp, 'grp');
	mkdir $dir or die $!;
	my $assembly = File::Spec->catfile($dir, 'scaffolds.fasta.filt');
	write_file($assembly, fasta_text(@newAssembly));
	utime 2_000_000, 2_000_000, $assembly or die $!;
	my $cram = File::Spec->catfile($dir, 'mMUCO44s10-smd.cram');
	write_file($cram, header_text(@oldAssembly));
	my $stamp = File::Spec->catfile($dir, 'mMUCO44s10-smd.reference.stat');
	# The stamp names the current assembly file although the CRAM targets the
	# old one: the size/mtime check alone accepted this mapping.
	my @assemblyStat = stat($assembly);
	write_file($stamp, "$assemblyStat[7] $assemblyStat[9]\n");
	my %common = (reference => $assembly, stamp => $stamp, samtools => $samtools);

	my $state = mapping_reference_state(%common, alignment => $cram, require_stamp => 1);
	is($state->{ok}, 0, 'a CRAM of the previous assembly is rejected despite a current stamp');
	is($state->{checked}, 'header', 'the decision comes from the sequence dictionary');
	like($state->{reason}, qr/contig 'sMUCO44s2M12__C1_L=560=' of the mapping is not in the assembly/,
		'the reason names a contig of the previous assembly');
	is(read_file($stamp), "$assemblyStat[7] $assemblyStat[9]\n", 'a rejected mapping keeps its stamp');
	$state = mapping_reference_state(%common, alignment => $cram, require_stamp => 0);
	is($state->{ok}, 0, 'the mismatch is found for non-hybrid assemblies as well');

	write_file($cram, header_text(@newAssembly));
	unlink $stamp;
	my $calls = samtools_calls($samtoolsLog);
	$state = mapping_reference_state(%common, alignment => $cram);
	is($state->{ok}, 1, 'a remapped CRAM matches the current assembly');
	is($state->{checked}, 'header', 'a mapping without stamp is checked through its header');
	is(samtools_calls($samtoolsLog), $calls + 1, 'samtools read the header once');
	is(read_file($stamp), "$assemblyStat[7] $assemblyStat[9]\nverified\t4\n",
		'the match is recorded as a verified stamp');

	$state = mapping_reference_state(%common, alignment => $cram);
	is_deeply([@{$state}{qw(ok checked)}], [1, 'stamp'], 'a verified current stamp decides alone');
	is(samtools_calls($samtoolsLog), $calls + 1, 'later passes do not run samtools');

	utime 2_000_500, 2_000_500, $assembly or die $!;
	$state = mapping_reference_state(%common, alignment => $cram);
	is_deeply([@{$state}{qw(ok checked)}], [1, 'header'],
		'a touched assembly with the same sequences is checked again and accepted');
	like(read_file($stamp), qr/^\d+ 2000500\nverified\t4\n\z/, 'the stamp follows the new mtime');

	write_file($assembly, fasta_text(@oldAssembly));
	$state = mapping_reference_state(%common, alignment => $cram);
	is($state->{ok}, 0, 'a verified stamp of a replaced assembly does not protect the mapping');
	like($state->{reason}, qr/sMUCO44s2M12__C1_L=608=/, 'the replaced assembly is found through the header');
};

subtest 'mapping state without a readable alignment' => sub {
	my $assembly = File::Spec->catfile($tmp, 'noaln.fa');
	write_file($assembly, fasta_text(@newAssembly));
	utime 3_000_000, 3_000_000, $assembly or die $!;
	my @assemblyStat = stat($assembly);
	my $stamp = File::Spec->catfile($tmp, 'noaln.reference.stat');
	my $missing = File::Spec->catfile($tmp, 'removed-smd.cram');
	my %common = (reference => $assembly, stamp => $stamp, samtools => $samtools, alignment => $missing);

	my $state = mapping_reference_state(%common, require_stamp => 1);
	is($state->{ok}, 0, 'hybrid: a removed CRAM without stamp is remapped');
	like($state->{reason}, qr/no reference stamp/, 'the missing stamp is the reason');
	$state = mapping_reference_state(%common, require_stamp => 0);
	is_deeply([@{$state}{qw(ok checked)}], [1, 'none'], 'other assemblies keep a removed CRAM without stamp');

	write_file($stamp, "$assemblyStat[7] $assemblyStat[9]\n");
	$state = mapping_reference_state(%common, require_stamp => 1);
	is_deeply([@{$state}{qw(ok checked)}], [1, 'stamp'], 'hybrid: a current stamp keeps a removed CRAM');
	write_file($stamp, "1 2\n");
	$state = mapping_reference_state(%common, require_stamp => 1);
	is($state->{ok}, 0, 'hybrid: an outdated stamp without CRAM is remapped');
	$state = mapping_reference_state(%common, require_stamp => 0);
	is($state->{ok}, 1, 'other assemblies keep a removed CRAM with an outdated stamp');

	my $cram = File::Spec->catfile($tmp, 'unreadable-smd.cram');
	write_file($cram, header_text(@oldAssembly));
	local $ENV{MF4_FAKE_SAMTOOLS_FAIL} = 1;
	$state = mapping_reference_state(%common, alignment => $cram, require_stamp => 0);
	is($state->{ok}, 1, 'a failing samtools does not remap a non-hybrid mapping');
	like($state->{warning}, qr/could not read the sequence dictionary/, 'but it warns');
	$state = mapping_reference_state(%common, alignment => $cram, require_stamp => 1);
	is($state->{ok}, 0, 'hybrid: a failing samtools falls back to the outdated stamp');
};

done_testing();
