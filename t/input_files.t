use strict;
use warnings;
use Test::More;
use File::Path qw(make_path);
use File::Temp qw(tempdir);
use File::Basename qw(basename);
use File::Spec;
use Cwd qw(abs_path);
use List::Util qw(sum);
use FindBin qw($Bin);

use lib "$Bin/..";
use Mods::GenoMetaAss qw(
	parseSupportReads normaliseSupportReads discoverReadFiles readMap readMapS
	addFileLocs2AssmGrp getRawSeqsAssmGrp getCleanSeqsAssmGrp hasSuppRds
	getRawLibrariesAssmGrp getCleanLibrariesAssmGrp
);
use Mods::WorkflowControl qw(source_input_files);

my $tmp = tempdir(CLEANUP => 1);
my $read_dir = "$tmp/reads";
my $support_dir = "$tmp/support";
my $out_dir = "$tmp/out";
make_path($read_dir, $support_dir, $out_dir);

sub touch_file {
	my ($path, $contents) = @_;
	open(my $fh, '>', $path) or die "Cannot create $path: $!";
	print {$fh} defined($contents) ? $contents : "x\n";
	close($fh);
}

for my $file (qw(
	sample+1_L10_R1_001.fastq.gz sample+1_L10_R2_001.fastq.gz
	sample+1_L2_R1_001.fastq.gz sample+1_L2_R2_001.fastq.gz
	sample+1_single.fastq.gz unrelated_R1.fastq.gz
)) {
	touch_file("$read_dir/$file");
}

my $found = discoverReadFiles($read_dir, 'sample+1', {
	read1 => '.*R1.*\.fastq\.gz$',
	read2 => '.*R2.*\.fastq\.gz$',
	single => '.*single\.fastq\.gz$',
	bam => '', prefer_single => 0,
});
is_deeply(
	$found->{read1},
	[qw(sample+1_L2_R1_001.fastq.gz sample+1_L10_R1_001.fastq.gz)],
	'input discovery treats sample prefixes literally and naturally sorts lanes',
);
is_deeply(
	$found->{read2},
	[qw(sample+1_L2_R2_001.fastq.gz sample+1_L10_R2_001.fastq.gz)],
	'paired mates use the same natural lane order',
);
is_deeply($found->{single}, ['sample+1_single.fastq.gz'], 'unrelated files are excluded');
is(
	$found->{file_sizes}{'sample+1_L2_R1_001.fastq.gz'},
	-s "$read_dir/sample+1_L2_R1_001.fastq.gz",
	'input discovery returns the metadata gathered while classifying files',
);
ok(!exists $found->{file_sizes}{'unrelated_R1.fastq.gz'},
	'input discovery applies the sample prefix before gathering file metadata');

touch_file("$read_dir/sample+1_L3_R1_001.fastq.gz");
my $cache_bust_time = time + 2;
utime($cache_bust_time, $cache_bust_time, $read_dir) == 1
	or die "Cannot advance input-directory timestamp for cache test: $!";
my $pair_error = eval {
	discoverReadFiles($read_dir, 'sample+1', {
		read1 => '.*R1.*\.fastq\.gz$', read2 => '.*R2.*\.fastq\.gz$',
		single => '', bam => '', prefer_single => 0,
	});
	1;
};
ok(!$pair_error, 'unequal mate counts are rejected instead of silently dropping all pairs');
like($@, qr/Unequal paired-read counts/, 'mate-count error identifies the input problem');

my $overlap_dir = "$tmp/overlap";
make_path($overlap_dir);
touch_file("$overlap_dir/sample_R1.fastq.gz");
eval {
	discoverReadFiles($overlap_dir, 'sample', {
		read1 => '.*fastq\.gz$', read2 => '.*fastq\.gz$',
		single => '', bam => '', prefer_single => 0,
	});
};
like($@, qr/match both read-1 and read-2 patterns/, 'ambiguous mate regular expressions are rejected');

my ($support_tech, $support_paths) = parseSupportReads(
	'PB:long/a.fastq.gz;PB:long/b.fastq.gz', $tmp,
);
is($support_tech, 'PB', 'support technology is parsed once');
is_deeply(
	$support_paths,
	["$tmp/long/a.fastq.gz", "$tmp/long/b.fastq.gz"],
	'repeated support specifications are normalized and relative paths use the map input root',
);
is(
	normaliseSupportReads('ONT:C:\\reads\\ont.fastq.gz'),
	'ONT:C:\\reads\\ont.fastq.gz',
	'colons in absolute drive paths are preserved',
);
eval { parseSupportReads('PB:a.fastq.gz;ONT:b.fastq.gz', $tmp) };
like($@, qr/mixes technologies/, 'mixed support technologies in one sample are rejected clearly');

touch_file("$support_dir/a.fastq.gz");
touch_file("$support_dir/b.fastq.gz");
my $map_file = "$tmp/test.map";
open(my $map_fh, '>', $map_file) or die "Cannot create map: $!";
print {$map_fh} join("\t", '#SmplID', qw(Path SeqTech SupportReads AssmblGrps)), "\n";
print {$map_fh} "#DirPath $tmp\n#OutPath $out_dir\n#RunID run\n";
print {$map_fh} join("\t", 'S1', 'reads', 'ill',
	'PB:support/a.fastq.gz;PB:support/b.fastq.gz', 'groupA'), "\n";
close($map_fh);
my ($map, $groups) = readMap($map_file, -1, {}, {}, 0);
is(
	$map->{S1}{SupportReads},
	"PB:$tmp/support/a.fastq.gz,$tmp/support/b.fastq.gz",
	'mapping-file support inputs are stored in one canonical representation',
);
is(
	$groups->{groupA}{SupportReads},
	$map->{S1}{SupportReads},
	'assembly-group support summary has no synthetic leading comma',
);

my $transfer_parent = "$tmp/Ileal_samples";
my $transfer_dir = "$transfer_parent/Transfer";
make_path($transfer_dir);
touch_file("$transfer_dir/IL7_1.fq.gz");
touch_file("$transfer_dir/IL7_2.fq.gz");
my $prefix_map_file = "$tmp/prefix_input_root.map";
open(my $prefix_map_fh, '>', $prefix_map_file) or die "Cannot create map: $!";
print {$prefix_map_fh} join("\t", '#SmplID', qw(SmplPrefix SeqTech)), "\n";
print {$prefix_map_fh} "#DirPath\t$transfer_dir/\n#OutPath\t$out_dir\n#RunID\tprefix_run\n";
print {$prefix_map_fh} join("\t", 'IL7', 'IL7_', 'ill'), "\n";
close($prefix_map_fh);
my ($prefix_map) = readMap($prefix_map_file, -1, {}, {}, 0);
is($prefix_map->{IL7}{rddir}, "$transfer_dir/",
	'#DirPath remains the primary input directory for SmplPrefix-only map rows');
my $prefix_found = discoverReadFiles($prefix_map->{IL7}{rddir}, $prefix_map->{IL7}{prefix}, {
	read1 => '.*1\\.fq\\.gz$', read2 => '.*2\\.fq\\.gz$',
	single => '', bam => '', prefer_single => 0,
});
is_deeply(
	source_input_files($prefix_map->{IL7}{rddir}, @{$prefix_found->{read1}}),
	["$transfer_dir/IL7_1.fq.gz"],
	'unzip source resolution retains the complete map #DirPath including its final directory',
);

my $bam_dir = "$tmp/bam_reads";
make_path($bam_dir);
touch_file("$bam_dir/QIBS1.hifi_reads.bam");
touch_file("$bam_dir/QIBS10.hifi_reads.bam");
my $bam_map_file = "$tmp/bam_only.map";
open(my $bam_map_fh, '>', $bam_map_file) or die "Cannot create map: $!";
print {$bam_map_fh} join("\t", '#SmplID', qw(SmplPrefix SeqTech SupportReads AssmblGrps)), "\r\n";
print {$bam_map_fh} "#DirPath $bam_dir\r\n#OutPath $out_dir\r\n#RunID bam_run\r\n";
print {$bam_map_fh} join("\t", 'QIBS1.', 'QIBS1.hifi_reads.bam', 'PB'), "\r\n";
print {$bam_map_fh} join("\t", 'QIBS10', 'QIBS10.hifi_reads.bam', 'PB'), "\r\n";
close($bam_map_fh);
my $bam_map_warnings = '';
my ($bam_map, $bam_groups);
{
	local $SIG{__WARN__} = sub { $bam_map_warnings .= join('', @_); };
	($bam_map, $bam_groups) = readMap($bam_map_file, -1, {}, {}, 0);
}
is($bam_map_warnings, '', 'BAM-only map rows may omit unused trailing columns without warnings');
is($bam_map->{'QIBS1.'}{SupportReads}, '', 'omitted SupportReads is treated as empty');
is($bam_map->{'QIBS1.'}{AssGroup}, 0, 'omitted AssmblGrps gets an automatic group');
my $bam_found = discoverReadFiles($bam_dir, 'QIBS1.', {
	read1 => '', read2 => '', single => '', bam => '.*\.bam$', prefer_single => 0,
});
is_deeply(
	$bam_found->{bam},
	['QIBS1.hifi_reads.bam'],
	'BAM-only primary input is discovered from its sample prefix',
);


my $accession_map_file = "$tmp/accession_only.map";
open(my $accession_map_fh, '>', $accession_map_file)
	or die "Cannot create map: $!";
print {$accession_map_fh} join("\t", '#SmplID', qw(ENAdownload SeqTech)), "\n";
print {$accession_map_fh} "#OutPath\t$out_dir\n#RunID\taccession_run\n";
print {$accession_map_fh} join("\t", 'Public1', 'ERR123456', ''), "\n";
close($accession_map_fh);
my ($accession_map) = readMap($accession_map_file, -1, {}, {}, 0);
is($accession_map->{Public1}{dir}, '', 'accession-only rows have no Path designation');
is($accession_map->{Public1}{prefix}, '', 'accession-only rows have no SmplPrefix designation');
is($accession_map->{Public1}{rddir}, '', 'archive scratch is not represented as a map input path');
ok($accession_map->{Public1}{hasPrimaryRds}, 'an ENA accession registers primary reads');
is($accession_map->{Public1}{SeqTech}, 'ill', 'empty archive SeqTech defaults to illumina');
is($accession_map->{Public1}{SeqTechDeclared}, '', 'default technology remains distinguishable from a declaration');
like($accession_map->{Public1}{wrdir}, qr{/Public1/$},
	'accession output is keyed by SmplID even without a local input path');

my $sra_map_file = "$tmp/sra_only.map";
open(my $sra_map_fh, '>', $sra_map_file) or die "Cannot create map: $!";
print {$sra_map_fh} join("\t", '#SmplID', qw(SRAdownload SeqTech)), "\n";
print {$sra_map_fh} "#OutPath\t$out_dir\n#RunID\tsra_run\n";
print {$sra_map_fh} join("\t", 'Public2', 'SRR123456', 'ONT'), "\n";
close($sra_map_fh);
my ($sra_map) = readMap($sra_map_file, -1, {}, {}, 0);
is($sra_map->{Public2}{SeqTech}, 'ONT',
	'an explicit sequencing technology is accepted for an accession-only row');
ok($sra_map->{Public2}{hasPrimaryRds}, 'an SRA accession registers primary reads');

my $mixed_source_map = "$tmp/mixed_source.map";
open(my $mixed_source_fh, '>', $mixed_source_map) or die "Cannot create map: $!";
print {$mixed_source_fh} join("\t", '#SmplID', qw(Path ENAdownload)), "\n";
print {$mixed_source_fh} "#DirPath\t$tmp\n#OutPath\t$out_dir\n#RunID\tmixed_run\n";
print {$mixed_source_fh} join("\t", 'InvalidRemote', 'reads', 'ERR123456'), "\n";
close($mixed_source_fh);
eval { readMap($mixed_source_map, -1, {}, {}, 0) };
like($@, qr/archive download ID and a local Path\/SmplPrefix/,
	'accession-backed rows cannot also select local primary input');

my $double_archive_map = "$tmp/double_archive.map";
open(my $double_archive_fh, '>', $double_archive_map) or die "Cannot create map: $!";
print {$double_archive_fh} join("\t", '#SmplID', qw(ENAdownload SRAdownload)), "\n";
print {$double_archive_fh} "#OutPath\t$out_dir\n#RunID\tdouble_run\n";
print {$double_archive_fh} join("\t", 'InvalidProvider', 'ERR123456', 'SRR123456'), "\n";
close($double_archive_fh);
eval { readMap($double_archive_map, -1, {}, {}, 0) };
like($@, qr/defines ENAdownload and SRAdownload/,
	'a sample must choose one archive provider');

my $gsa_map_file = "$tmp/gsa_only.map";
open(my $gsa_map_fh, '>', $gsa_map_file) or die "Cannot create map: $!";
print {$gsa_map_fh} join("\t", '#SmplID', qw(GSAdownload SeqTech)), "\n";
print {$gsa_map_fh} "#OutPath\t$out_dir\n#RunID\tgsa_run\n";
print {$gsa_map_fh} join("\t", 'Public3', ' CRA002976/CRR151603 ', ''), "\n";
close($gsa_map_fh);
my ($gsa_map) = readMap($gsa_map_file, -1, {}, {}, 0);
is($gsa_map->{Public3}{GSA_download}, 'CRA002976/CRR151603',
	'a GSAdownload-only map is accepted and its accession trimmed');
ok($gsa_map->{Public3}{hasPrimaryRds}, 'a GSA accession registers primary reads');
is($gsa_map->{Public3}{dir}, '', 'GSA rows have no Path designation');
like($gsa_map->{Public3}{wrdir}, qr{/Public3/$}, 'GSA output is keyed by SmplID');

my $gsa_double_map = "$tmp/gsa_double.map";
open(my $gsa_double_fh, '>', $gsa_double_map) or die "Cannot create map: $!";
print {$gsa_double_fh} join("\t", '#SmplID', qw(ENAdownload GSAdownload)), "\n";
print {$gsa_double_fh} "#OutPath\t$out_dir\n#RunID\tgsa_double_run\n";
print {$gsa_double_fh} join("\t", 'InvalidProvider2', 'ERR123456', 'CRA002976'), "\n";
close($gsa_double_fh);
eval { readMap($gsa_double_map, -1, {}, {}, 0) };
like($@, qr/defines ENAdownload and GSAdownload/,
	'a GSA accession cannot be combined with another archive');

my %assembly_groups = (groupA => { CleanSeqs => {}, RawSeqs => {}, InputOrder => [] });
my $raw_b = {
	pa1 => ['B.1.fq.gz'], pa2 => ['B.2.fq.gz'], pas => [], libInfo => ['B'], seqTech => 'ill',
	paX1 => [], paX2 => [], paXs => [], libInfoX => [], seqTechX => '',
};
my $clean_b = {
	arp1 => ['B.1.clean.fq.gz'], arp2 => ['B.2.clean.fq.gz'], singAr => [], readTec => 'ill',
	arpX1 => [], arpX2 => [], singArX => [], readTecX => '',
};
my $raw_a = {
	pa1 => ['A.1.fq.gz'], pa2 => ['A.2.fq.gz'], pas => [], libInfo => ['A'], seqTech => 'ill',
	paX1 => [], paX2 => [], paXs => ['A.long.fq.gz'], libInfoX => ['ONT'], seqTechX => 'ONT',
};
my $clean_a = {
	arp1 => ['A.lane1.1.clean.fq.gz', 'A.lane2.1.clean.fq.gz'],
	arp2 => ['A.lane1.2.clean.fq.gz', 'A.lane2.2.clean.fq.gz'],
	singAr => [], readTec => 'ill', arpX1 => [], arpX2 => [],
	singArX => ['A.long.clean.fq.gz'], readTecX => 'ONT',
};
addFileLocs2AssmGrp(\%assembly_groups, 'groupA', 'B', $clean_b, $raw_b);
addFileLocs2AssmGrp(\%assembly_groups, 'groupA', 'A', $clean_a, $raw_a);
my $raw_libraries = getRawLibrariesAssmGrp(\%assembly_groups, 'groupA', 0);
is_deeply([map { $_->{sample} } @{$raw_libraries}], [qw(B A)],
	'assembly groups expose ordered explicit raw-library records');
my $clean_libraries = getCleanLibrariesAssmGrp(\%assembly_groups, 'groupA', 0);
is_deeply([map { $_->{files}{r1} } @{$clean_libraries}],
	['B.1.clean.fq.gz', 'A.lane1.1.clean.fq.gz', 'A.lane2.1.clean.fq.gz'],
	'assembly groups aggregate explicit clean-library records without truncation');
my ($raw_r1) = getRawSeqsAssmGrp(\%assembly_groups, 'groupA', 0);
is_deeply($raw_r1, ['B.1.fq.gz', 'A.1.fq.gz'], 'assembly-group raw inputs retain map/insertion order');
my ($clean_r1, $clean_r2, undef, $clean_tech) = getCleanSeqsAssmGrp(\%assembly_groups, 'groupA', 0);
is_deeply(
	$clean_r1,
	['B.1.clean.fq.gz', 'A.lane1.1.clean.fq.gz', 'A.lane2.1.clean.fq.gz'],
	'multiple cleaned libraries are retained rather than truncating to the first file',
);
is_deeply($clean_r2, ['B.2.clean.fq.gz', 'A.lane1.2.clean.fq.gz', 'A.lane2.2.clean.fq.gz'], 'clean mate arrays remain aligned');
is_deeply($clean_tech, [qw(ill ill ill)], 'read technology remains aligned with expanded clean libraries');
ok(!hasSuppRds(\%assembly_groups, 'groupA', 'B'), 'empty support arrays do not count as support reads');
ok(hasSuppRds(\%assembly_groups, 'groupA', 'A'), 'non-empty support input is detected');

# ---------------- #inputFQregex1, #inputFQregex2 and #inputFQregexSingle map lines ----------------
# A line sets a read-file pattern for the rows after it, until the next line of the same tag; rows before
# any such line use the command-line options. MATAF4.pl's discoverSampleInputs runs on the readMap result.
our (%MFconfig, %map);
{
	open(my $fh, '<', "$Bin/../MATAF4.pl") or die "Cannot read MATAF4.pl: $!";
	my $source = do { local $/; <$fh> };
	my ($body) = $source =~ /(^sub discoverSampleInputs[^\n]*\{.*?^\})/ms;
	die "Missing sub discoverSampleInputs in MATAF4.pl\n" unless defined $body;
	eval $body; die "discoverSampleInputs: $@" if $@;
}
sub write_lines {
	my ($path, @lines) = @_;
	open(my $fh, '>', $path) or die "Cannot create $path: $!";
	print {$fh} map { "$_\n" } @lines;
	close($fh);
}
my $regex_dir = "$tmp/regex_reads";
make_path($regex_dir);
# every sample has files of both namings, _1/_2 and _R1_001/_R2_001, and a single-read file
for my $sample (qw(Cmd Map1 Map2 Mix)) {
	touch_file("$regex_dir/$sample.lane$_")
		for qw(_1.fq.gz _2.fq.gz _R1_001.fastq.gz _R2_001.fastq.gz .single.fastq.gz);
}
my $regex_map_file = "$tmp/regex_lines.map";
write_lines($regex_map_file,
	"#SmplID\tSmplPrefix",
	"#DirPath\t$regex_dir",
	"#OutPath\t$out_dir",
	"#RunID\tregex_run",
	"Cmd\tCmd.",
	"#inputFQregex1\t ".'_R1_001\.fastq\.gz$'."  \tnewer runs", #spaces around the value, a note after a tab
	"#inputFQregex2\t".'_R2_001\.fastq\.gz$',
	"Map1\tMap1.",
	"#inputFQregexSingle\t".'\.single\.fastq\.gz$',
	"Map2\tMap2.",
	"#inputFQregex1\t".'_1\.fq\.gz$',
	"#inputFQregex2\t".'_2\.fq\.gz$',
	"Mix\tMix.",
);
my ($regex_map) = readMap($regex_map_file, -1, {}, {}, 0);
ok(!exists $regex_map->{Cmd}{$_}, "a row before any map line has no $_")
	for qw(inputFQregex1 inputFQregex2 inputFQregexSingle);
is($regex_map->{Map1}{inputFQregex1}, '_R1_001\.fastq\.gz$',
	'the value runs to the next tab, without the spaces around it');
is($regex_map->{Map2}{inputFQregex1}, '_R1_001\.fastq\.gz$', 'a map line applies to all rows after it');
ok(!exists $regex_map->{Map1}{inputFQregexSingle}, 'a row before a #inputFQregexSingle line has none');
is($regex_map->{Mix}{inputFQregex1}, '_1\.fq\.gz$', 'a later line of the same tag replaces the pattern');
is($regex_map->{Mix}{inputFQregexSingle}, '\.single\.fastq\.gz$', 'lines of other tags keep their pattern');

%map = %{$regex_map};
%MFconfig = (readsRpairs => -1, rawFileSrchStr1 => '_1\.fq\.gz$', rawFileSrchStr2 => '_2\.fq\.gz$',
	rawFileSrchStrSingl => '', rawFileBamSrchSing => '', prefSinglFQgreps => 0, doDateFileCheck => 0);
sub discovered {
	my ($sample) = @_;
	my $found = discoverSampleInputs($sample);
	is($found->{primary_error}, '', "$sample: no discovery error");
	return [map { @{$found->{primary}{$_}} } qw(read1 read2 single)];
}
is_deeply(discovered('Cmd'), [qw(Cmd.lane_1.fq.gz Cmd.lane_2.fq.gz)],
	'a row before the map lines uses the command-line patterns');
is_deeply(discovered('Map1'), [qw(Map1.lane_R1_001.fastq.gz Map1.lane_R2_001.fastq.gz)],
	'a row after the map lines uses their patterns, not the command line');
is_deeply(discovered('Map2'), [qw(Map2.lane_R1_001.fastq.gz Map2.lane_R2_001.fastq.gz Map2.lane.single.fastq.gz)],
	'#inputFQregexSingle adds single-read files');
is_deeply(discovered('Mix'), [qw(Mix.lane_1.fq.gz Mix.lane_2.fq.gz Mix.lane.single.fastq.gz)],
	'later map lines give the later rows their patterns');
my $map2_patterns = discoverSampleInputs('Map2')->{primary_patterns};
is($map2_patterns->{read1_from}, 'map line #inputFQregex1', 'the patterns record that a map line set them');
like(discoverSampleInputs('Cmd')->{primary_patterns}{single_from}, qr/option -inputFQregexSingle/,
	'and when the command line set them');

my $cached = discoverSampleInputs('Map1');
is(discoverSampleInputs('Map1'), $cached, 'the discovery of a sample is cached');
delete @{$map{Map1}}{qw(inputFQregex1 inputFQregex2)};
is_deeply(discovered('Map1'), [qw(Map1.lane_1.fq.gz Map1.lane_2.fq.gz)],
	'the cache does not return files found with other patterns');
$MFconfig{readsRpairs} = 0;
is_deeply(discovered('Map2'), [qw(Map2.lane.single.fastq.gz)],
	'-pairedReadInput 0: read pairs are not searched, even with map lines');

for my $bad (["#inputFQregex2\t", 'has no value', 'an empty value'],
		["#inputFQregex2\t   ", 'has no value', 'a value of spaces'],
		["#inputFQregexSingle\t(unclosed", 'is not a valid regular expression', 'an invalid regular expression']) {
	my ($line, $message, $what) = @{$bad};
	my $bad_map = "$tmp/regex_bad.map";
	write_lines($bad_map, "#SmplID\tSmplPrefix", "#DirPath\t$regex_dir", "#OutPath\t$out_dir",
		"#RunID\tregex_bad", "Cmd\tCmd.", $line, "Map1\tMap1.");
	ok(!eval { readMap($bad_map, -1, {}, {}, 0); 1 }, "$what stops readMap");
	(my $tag = $line) =~ s/\t.*//s;
	like($@, qr/line 6 of map \Q$bad_map\E: \Q$tag\E.*\Q$message\E/, "$what: the message names the line and the tag");
}

# each map of a readMapS set starts again from the command line
my $second_map_file = "$tmp/regex_second.map";
write_lines($second_map_file, "#SmplID\tSmplPrefix", "#DirPath\t$regex_dir", "#OutPath\t$out_dir",
	"#RunID\tregex_run", "Second\tSecond.");
my ($maps) = readMapS("$regex_map_file,$second_map_file", 0);
is($maps->{Mix}{inputFQregex1}, '_1\.fq\.gz$', 'readMapS: the first map keeps its lines');
ok(!exists $maps->{Second}{inputFQregex1} && !exists $maps->{Second}{inputFQregexSingle},
	'readMapS: rows of the next map use the command line');

done_testing();
