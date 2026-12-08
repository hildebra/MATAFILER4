use strict;
use warnings;

# helpers/install/funcDBs.pl prepares the functional databases (KOfam, AMRFinderPlus, mobileOG-db, CARD, VFDB,
# TCDB, CAZy from dbCAN) in the folders of their config keys, and installer.sh runs it for each
# (install_functional_databases). The sources are stood in for by small files of the same formats, served by
# a stand-in wget; a stand-in diamond writes the index. The prepared databases are then read by
# parseBlastFunct2.pl, as the pipeline reads them.

use Cwd qw(abs_path);
use File::Path qw(make_path remove_tree);
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use IO::Compress::Gzip qw(gzip $GzipError);
use IO::Compress::Zip qw(zip $ZipError);
use IO::Uncompress::Gunzip qw(gunzip $GunzipError);
use Test::More;

plan skip_all => 'bash, tar and bzip2 are needed'
	if system('bash', '-c', 'command -v tar >/dev/null && command -v bzip2 >/dev/null') != 0;

my $repo = abs_path("$Bin/..");
$repo =~ s{\\}{/}g;
my $funcDBs = "$repo/helpers/install/funcDBs.pl";
my $root = tempdir(CLEANUP => 1);
$root =~ s{\\}{/}g;
# work in the temporary folder: a relative path from a broken table must not land in the repository
chdir $root or die "Cannot change to $root: $!\n";
END { chdir '/' }

sub write_file { my ($path, $text) = @_; open my $w, '>', $path or die "$path: $!\n"; binmode $w; print {$w} $text; close $w; }
sub read_file { my ($path) = @_; open my $r, '<', $path or return undef; local $/; my $t = <$r>; close $r; return $t; }
sub gz_file { my ($path, $text) = @_; gzip(\$text => $path) or die $GzipError; }
sub read_gz { my ($path) = @_; my $t = ''; gunzip($path => \$t, MultiStream => 1) or die $GunzipError; return $t; }

# ---------------- the files the sources deliver, by the last element of their URL ----------------
my $fix = "$root/fixtures";
make_path($fix);
my $hmm = sub {
	my ($name, $acc, @extra) = @_;
	return join('', "HMMER3/f [3.4 | Aug 2023]\nNAME  $name\n", (defined $acc ? "ACC   $acc\n" : ''), "LENG  10\n",
		map("$_\n", @extra), "STATS LOCAL MSV -9.1 0.7\nHMM          A        C\n  1   1.0 2.0\n//\n");
};
# KOfam: ko_list (K00002 has no threshold) and one profile per KO, with a list of KOs (*.hal) in the archive
gz_file("$fix/ko_list.gz", join('', "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition\n",
	"K00001\t30.5\tfull\tall\t0.9\t10\t10\t100\t90\t5\t0.6\talcohol dehydrogenase\n",
	"K00002\t-\t-\t-\t-\t1\t1\t-\t-\t-\t-\tno threshold\n",
	"K00003\t50.0\tdomain\ttrim\t0.9\t10\t10\t100\t90\t5\t0.6\thomoserine dehydrogenase\n"));
make_path("$root/kofam_src/profiles");
write_file("$root/kofam_src/profiles/$_.hmm", $hmm->($_)) for qw(K00001 K00002 K00003);
write_file("$root/kofam_src/profiles/prokaryote.hal", "K00001.hmm\nK00002.hmm\nK00003.hmm\n");
system('tar', '-czf', "$fix/profiles.tar.gz", '-C', "$root/kofam_src", 'profiles') == 0 or die "tar failed\n";
# AMRFinderPlus: one model with TC lines, one whose cutoffs come from fam.tsv, one without any (left out)
write_file("$fix/fam.tsv", join('', join("\t", split ' ', '#node_id parent_node_id gene_symbol hmm_id hmm_tc1 hmm_tc2 blastrule_complete_ident
		blastrule_complete_wp_coverage blastrule_complete_br_coverage blastrule_partial_ident blastrule_partial_wp_coverage
		blastrule_partial_br_coverage reportable type subtype class subclass family_name') . "\n",
	join("\t", 'blaTEM', 'BLA-A', 'blaTEM', 'NF000001.1', 500, 450, ('-') x 6, 1, 'AMR', 'AMR', 'BETA-LACTAM', 'BETA-LACTAM', 'TEM family class A beta-lactamase') . "\n",
	join("\t", 'aac6', 'AAC', 'aac(6\')', 'NF000002.1', 300, 200, ('-') x 6, 1, 'AMR', 'AMR', 'AMINOGLYCOSIDE/QUINOLONE', 'AMIKACIN', 'aminoglycoside acetyltransferase') . "\n",
	join("\t", 'efflux', 'ALL', 'efx', 'NF000003.1', '-', '-', ('-') x 6, 0, 'AMR', 'AMR', 'EFFLUX', 'EFFLUX', 'not reported efflux family') . "\n",
	join("\t", 'ALL', '', '', '-', '-', '-', ('-') x 6, 0, '', '', '', '', 'root') . "\n"));
write_file("$fix/AMR.LIB", $hmm->('blaTEM', 'NF000001.1', 'TC    500 450;') . $hmm->('aac6', 'NF000002.1') . $hmm->('efflux', 'NF000003.1'));
# mobileOG-db: the download page links the release archive (a signed link); the archive holds the protein FASTA
my $mobileHeader = 'mobileOG_000000001|tnpA|WP_000000001.1|integration/excision|transposase activity|ISFinder|Experimental';
(my $mobileId = $mobileHeader) =~ tr/ /_/; # the header as mobileOG-db.faa has it, and as DIAMOND reports the subject
write_file("$fix/database_download", qq{<!DOCTYPE html>\n<html><body><a href="https://files.example.org/release/beatrix-1-6_v1_all.zip?X-Amz-Signature=abc&amp;X-Amz-Expires=900">All Data</a></body></html>\n});
my $mobileFasta = ">mobileOG_000000001|tnpA|WP_000000001.1|integration/excision|transposase activity|ISFinder|Experimental\nMKTAYIAKQRQISFVKSHFSRQ\n"
	. ">mobileOG_000000002|traG|WP_000000002.1|transfer|conjugation|ICEberg|Predicted\nMSLNEQAAALLVGRLSKAQ\n";
zip(\$mobileFasta => "$fix/beatrix-1-6_v1_all.zip", Name => 'beatrix-1-6_v1_all/mobileOG-db_beatrix-1.6.All.faa') or die $ZipError;
# CARD: card.json with a protein homolog model (kept) and a protein variant model (left out)
make_path("$root/card_src");
write_file("$root/card_src/card.json", <<'JSON');
{"_version": "4.0.2",
 "1": {"model_type": "protein homolog model", "model_name": "TEM-1", "CARD_short_name": "TEM-1", "ARO_accession": "3000873",
       "model_param": {"blastp_bit_score": {"param_value": "500"}},
       "ARO_category": {"36": {"category_aro_class_name": "Drug Class", "category_aro_name": "penam"},
                        "37": {"category_aro_class_name": "Drug Class", "category_aro_name": "cephalosporin"},
                        "38": {"category_aro_class_name": "AMR Gene Family", "category_aro_name": "TEM beta-lactamase"},
                        "39": {"category_aro_class_name": "Resistance Mechanism", "category_aro_name": "antibiotic inactivation"}},
       "model_sequences": {"sequence": {"101": {"protein_sequence": {"accession": "AAP20891.1", "sequence": "MSIQHFRVALIPFFAAFCLPVFA"}}}}},
 "2": {"model_type": "protein variant model", "model_name": "gyrA mutant", "ARO_accession": "3003294",
       "model_param": {"blastp_bit_score": {"param_value": "800"}},
       "model_sequences": {"sequence": {"102": {"protein_sequence": {"accession": "CAA00001.1", "sequence": "MSDLAREITPVNIEEELKSS"}}}}}}
JSON
system('tar', '-cjf', "$fix/broadstreet-v4.0.2.tar.bz2", '-C', "$root/card_src", './card.json') == 0 or die "tar failed\n";
# VFDB: both protein sets, gzipped
my $vfA = '>VFG000076(gb|NP_460360) (ssaQ) type III secretion system protein SsaQ [TTSS (SPI-2 encode) (VF0036) - Effector delivery system (VFC0086)] [Salmonella enterica]';
my $vfB = '>VFG001234(gb|WP_000000001) (fimA) type 1 fimbrial major subunit FimA [Type 1 fimbriae (VF0221) - Adherence (VFC0001)] [Escherichia coli CFT073]';
gz_file("$fix/VFDB_setA_pro.fas.gz", "$vfA\nMSTAAAA\n");
gz_file("$fix/VFDB_setB_pro.fas.gz", "$vfA\nMSTAAAA\n$vfB\nMFFFFFF\n");
# TCDB: the FASTA (one header that is not gnl|TC-DB|accession|TC-number is left out) and the family names
write_file("$fix/tcdb", ">gnl|TC-DB|P0A334|1.A.1.1.1 Voltage-gated potassium channel KcsA\nMPPMLSGLLARLVKLLLGRHG\n"
	. ">gnl|TC-DB|Q9X1|2.A.1.1.1 Lactose permease\nMYYLKNTNFWMFGLFFFFY\n>other header\nMAAA\n");
write_file("$fix/families.py", "1.A.1\tThe Voltage-gated Ion Channel (VIC) Superfamily\n2.A.1\tThe Major Facilitator Superfamily (MFS)\n");
# CAZy (dbCAN): the family-substrate table and the FASTA; a sequence without any family is left out
write_file("$fix/fam-substrate-mapping.tsv", "Substrate_high_level\tSubstrate_Simple\tFamily\tName\tEC_Number\n"
	. "starch\tstarch\tGH13\talpha-amylase\t3.2.1.1\nchitin;peptidoglycan\tchitin\tGH18\tchitinase\t3.2.1.14\n");
write_file("$fix/CAZyDB.08052026.fa", ">ACC1|GH13_14|CBM48|3.2.1.1\nMKQQKRLYARLLTLLFALIFLLPHSAA\n"
	. ">ACC2|GH18|3.2.1.14\nMRKFNKPLLALLIGSTLCSAAQA\n>ACC3|3.2.1.1\nMAAAAAAAAAAAAAAAA\n");

# ---------------- stand-ins: wget serves the fixtures, diamond makedb writes an index ----------------
my $bin = "$root/bin";
make_path($bin);
write_file("$bin/wget", <<'FAKE');
#!/usr/bin/env perl
# stand-in for "wget -q --tries=2 --timeout=60 -O FILE URL": copies the fixture named like the URL's last path element
use strict; use warnings;
my ($out, $url);
while (@ARGV) { my $a = shift @ARGV; if ($a eq '-O') { $out = shift @ARGV } elsif ($a !~ /^-/) { $url = $a } }
open my $log, '>>', $ENV{FAKE_WGET_LOG} or die; print {$log} "$url\n"; close $log;
(my $name = $url) =~ s/\?.*//;
$name =~ s{.*/}{};
if (($ENV{FAKE_WGET_HTML} // '') eq $name) { open my $o, '>', $out or die; print {$o} "<!DOCTYPE html><html>Checking your browser</html>\n"; exit 0; }
my $src = "$ENV{FAKE_FIXTURES}/$name";
exit 8 unless -e $src;
open my $in, '<:raw', $src or die; open my $o, '>:raw', $out or die; local $/; print {$o} scalar <$in>; close $o;
FAKE
write_file("$bin/diamond", <<'FAKE');
#!/usr/bin/env perl
# stand-in for "diamond makedb --in FASTA -d NAME -p N --quiet": writes NAME.dmnd
use strict; use warnings;
die "unexpected diamond call: @ARGV\n" unless ($ARGV[0] // '') eq 'makedb';
my %a; for (my $i = 1; $i < @ARGV; $i++) { $a{$ARGV[$i]} = $ARGV[$i + 1] if $ARGV[$i] =~ /^-/; }
open my $o, '>', "$a{-d}.dmnd" or die; print {$o} "index of $a{'--in'}\n"; close $o;
FAKE
chmod 0755, "$bin/wget", "$bin/diamond";
$ENV{PATH} = "$bin:$ENV{PATH}";
$ENV{FAKE_FIXTURES} = $fix;
my $wgetLog = "$root/wget.log";
$ENV{FAKE_WGET_LOG} = $wgetLog;
sub downloads {
	my @urls = -e $wgetLog ? grep { length } split /\n/, read_file($wgetLog) : ();
	unlink $wgetLog;
	return @urls;
}
sub funcdbs {
	my @args = @_;
	my $out = `"$^X" "$funcDBs" @args 2>&1`;
	return ($? >> 8, $out);
}

# ---------------- the table and the folders of the config values ----------------
my ($rc, $out) = funcdbs('table');
is($rc, 0, 'funcDBs.pl table runs');
my %db = map { my @f = split /\t/; ($f[0] => {name => $f[1], key => $f[2], version => $f[3], folder => $f[4]}) } grep { length } split /\n/, $out;
is_deeply([sort keys %db], [qw(amrfinder card cazy kofam mobileog tcdb vfdb)], 'seven databases');
is_deeply({map { ($_ => $db{$_}{key}) } keys %db}, {kofam => 'FOAMhmm_DB', amrfinder => 'ABresHMM_DB', mobileog => 'ACL_path_DB',
	card => 'ABRcard_path_DB', vfdb => 'VirDB_path_DB', tcdb => 'TCDB_path_DB', cazy => 'CAZy_path_DB'}, 'each with the config key the pipeline reads');

($rc, $out) = funcdbs('dir', 'kofam', '/db/Funct/KOfam/2026-10-01/kofam.hmm');
is($out, "/db/Funct/KOfam/2026-10-01\n", 'a database named by a file goes into that file\'s folder');
($rc, $out) = funcdbs('dir', 'kofam', '/db/Funct/FOAM/FOAM-hmm_rel1.hmm');
isnt($rc, 0, 'a config value naming another database\'s file is refused');
like($out, qr/FOAMhmm_DB in config\.txt is .*not a file named kofam\.hmm/, 'and the message names the key and the expected file');
($rc, $out) = funcdbs('dir', 'card', '/db/Funct/CARD/4.0.2/');
is($out, "/db/Funct/CARD/4.0.2\n", 'a folder value is used as it is');

# the defaults of Mods/config_DBs.txt are the versioned folders of funcDBs.pl, under DBDir/Funct/
my $dbDir = "$root/DBs";
make_path($dbDir);
sub site_config {
	my ($name, $dir, @extra) = @_;
	my $path = "$root/$name";
	write_file($path, join '', map { "$_\n" } "MFLRDir\t$repo/", "DBDir\t$dir/", "CONDcmd\tmicromamba",
		"CONDA\teval \"\$([CONDcmd] shell hook -s bash)\"", "CONDAbaseEnv\tMF4", "Rscript\tRscript", @extra);
	return $path;
}
my $config = site_config('site.cfg', $dbDir);
my @ids = sort keys %db;
my @values = `"$^X" "$repo/helpers/install/configPath.pl" "$config" @{[map { $db{$_}{key} } @ids]}`;
chomp @values;
my %target;
for my $i (0 .. $#ids) {
	my $id = $ids[$i];
	($rc, $out) = funcdbs('dir', $id, $values[$i]);
	chomp $out;
	is($out, "$dbDir/Funct/$db{$id}{folder}", "$db{$id}{key}: the default is funcDBs.pl's folder for $db{$id}{name} $db{$id}{version}");
	$target{$id} = $out;
}

# ---------------- install each database ----------------
for my $id (@ids) {
	($rc, $out) = funcdbs('install', $id, $target{$id}, '--threads', 2);
	is($rc, 0, "$db{$id}{name} is installed") or diag $out;
	($rc, $out) = funcdbs('complete', $id, $target{$id});
	is($rc, 0, "$db{$id}{name}: every file the pipeline reads is there") or diag $out;
	ok(-s "$target{$id}/MF4.source.txt", "$db{$id}{name}: the folder names its source and licence");
}
my @urls = downloads();
ok((grep { m{/ko_list\.gz$} } @urls) && (grep { m{/beatrix-1-6_v1_all\.zip\?X-Amz-Signature=abc&X-Amz-Expires=900$} } @urls),
	'the sources were downloaded; the mobileOG archive through the signed link of its download page') or diag join("\n", @urls);

my $kofam = read_file("$target{kofam}/kofam.hmm");
is_deeply([sort $kofam =~ /^NAME\s+(\S+)/mg], [qw(K00001 K00003)], 'kofam.hmm holds the profiles with a threshold in ko_list');
like(read_file("$target{kofam}/ko_list"), qr/^K00003\t50\.0\tdomain/m, 'ko_list is unpacked next to it');
ok(!-e "$target{kofam}/profiles.tar.gz", 'the profile archive is removed');

my $amr = read_file("$target{amrfinder}/AMR.LIB");
is_deeply([$amr =~ /^ACC\s+(\S+)/mg], [qw(NF000001.1 NF000002.1)], 'AMR.LIB keeps the models with trusted cutoffs');
like($amr, qr/NAME  aac6\nACC   NF000002\.1\nLENG  10\nTC    300 200;\nSTATS/, 'a model without TC lines gets the cutoffs of fam.tsv');
my %anno = map { my @f = split /\t/; ($f[0] => $f[1]) } grep { !/^#/ } split /\n/, read_file("$target{amrfinder}/AMR.LIB.anno.tsv");
is_deeply(\%anno, {'NF000001.1' => 'blaTEM;BETA-LACTAM;BETA-LACTAM;AMR', 'NF000002.1' => 'aac6;AMIKACIN;AMINOGLYCOSIDE,QUINOLONE;AMR'},
	'AMR.LIB.anno.tsv: model -> family;subclass;class;subtype, a "/" between classes is an rtk AND');

like(read_file("$target{mobileog}/mobileOG-db.faa"), qr/^>\Q$mobileId\E\n/m, 'mobileOG-db.faa: blanks in headers become "_"');
my $cardMap = read_file("$target{card}/card.parsed.f11.tab.map");
is($cardMap, "AAP20891.1|ARO:3000873|TEM-1\tARO:3000873\tTEM-1\tcephalosporin,penam\t500\tTEM_beta-lactamase\tantibiotic_inactivation\n",
	'CARD: one row per protein homolog sequence (id, ARO, name, drug classes, bit-score cutoff, family, mechanism)');
like(read_file("$target{card}/card.parsed.f11.faa"), qr/^>AAP20891\.1\|ARO:3000873\|TEM-1\nMSIQHF/, 'CARD: the variant model is left out');
like(read_file("$target{vfdb}/VF.tab"), qr/^VFG001234\(gb\|WP_000000001\)\t/m, 'VFDB: VF.tab is built from the FASTA headers');
is(read_file("$target{tcdb}/tcdb.faa") =~ tr/>//, 2, 'TCDB: only gnl|TC-DB|accession|TC-number sequences are kept');
like(read_file("$target{tcdb}/TCDBhir.txt"), qr/\n1\.A - alpha-Type Channels - Channels\/Pores\n1\.A\.1 - The Voltage-gated Ion Channel \(VIC\) Superfamily\n/,
	'TCDB: TCDBhir.txt has the subclass and its families');
is(read_file("$target{cazy}/CAZyDB.fa"), ">GH13_14;CBM48|ACC1\nMKQQKRLYARLLTLLFALIFLLPHSAA\n>GH18|ACC2\nMRKFNKPLLALLIGSTLCSAAQA\n",
	'CAZy: headers are family;family|accession, EC numbers and sequences without a family are left out');
is(read_file("$target{cazy}/cazy_substrate_info.txt"), "#family\tsubstrates (dbCAN fam-substrate-mapping, Substrate_high_level)\nCBM48\t\nGH13_14\tstarch\nGH18\tchitin,peptidoglycan\n",
	'CAZy: substrates per family; a subfamily has those of its family');
for my $id (qw(mobileog card vfdb tcdb cazy)) {
	my ($fasta) = grep { -s "$target{$id}/$_.length" } map { s/\.db\.dmnd$//r } map { s{.*/}{}r } glob("$target{$id}/*.db.dmnd");
	ok(defined $fasta, "$db{$id}{name}: DIAMOND index and length table are built");
}

# a complete database is not downloaded again; --refresh 1 downloads it again
($rc, $out) = funcdbs('install', 'tcdb', $target{tcdb});
is_deeply([downloads()], [], 'an installed database is not downloaded again');
($rc, $out) = funcdbs('install', 'tcdb', $target{tcdb}, '--refresh', 1);
is(scalar(downloads()), 2, '--refresh 1 downloads it again');

# a server that answers with a browser check instead of the file
{
	local $ENV{FAKE_WGET_HTML} = 'VFDB_setA_pro.fas.gz';
	my $vfDir = "$root/vfdb_blocked";
	($rc, $out) = funcdbs('install', 'vfdb', $vfDir);
	isnt($rc, 0, 'a browser-check page instead of the VFDB file fails the installation');
	like($out, qr/did not deliver a gzip file.*\n.*download VFDB_setA_pro\.fas\.gz and VFDB_setB_pro\.fas\.gz/s, 'and says how to get the files by hand');
	ok(!glob("$vfDir/*.part") && !-e "$vfDir/VFDB_setA_pro.fas.gz", 'no partial download is left');
	downloads();
}

# ---------------- the prepared databases as the pipeline reads them (parseBlastFunct2.pl) ----------------
my $pb = "$repo/secScripts/functions/parseBlastFunct2.pl";
my $n = 0;
sub parse_genes {
	my ($DB, $dir, $fasta, @hits) = @_;
	my $d = "$root/parse" . (++$n);
	make_path("$d/tmp");
	my $in = "$d/DIAass_$DB.srt.gz";
	# each hit covers its whole subject (CARD scales its bit-score cutoff by the aligned fraction)
	my %len = map { split /\t/ } grep { length } split /\n/, read_file("$dir/$fasta.length");
	gz_file($in, join('', map { my $l = $len{$_->[1]} // die "No length of $_->[1] in $dir/$fasta.length\n";
		join("\t", $_->[0], $_->[1], 90, $l, 0, 0, 1, $l, 1, $l, '1e-80', 1000) . "\n" } @hits));
	my $rc = system("\"$^X\" -I$repo -I$repo/t/lib -MMFTestConfig $pb -i $in -DB $DB -mode 2 -singleSpecies 1 -calcGeneLengthNorm 0 -percID 25 "
		. "-minAlignLen 10 -minBitScore 45 -eval 1e-8 -LF $dir/$fasta.length -DButil $dir/ -tmp $d/tmp/ -summaryTbls 0 -queryType genes >$d/log 2>&1");
	return ($rc, -e "${in}geneAss.gz" ? {map { my ($g, $rest) = split /\t/, $_, 2; ($g => $rest) } grep { length } split /\n/, read_gz("${in}geneAss.gz")} : undef, $d);
}
my ($prc, $genes, $pd) = parse_genes('ACL', $target{mobileog}, 'mobileOG-db.faa', ['g1', $mobileId]);
is($prc, 0, 'ACL (mobileOG-db) hits are parsed') or diag read_file("$pd/log");
is_deeply($genes, {g1 => "mobileOG_000000001\tintegration/excision"}, 'ACL: each gene gets its mobileOG ID and the major category');
($prc, $genes, $pd) = parse_genes('CZy', $target{cazy}, 'CAZyDB.fa', ['g1', 'GH13_14;CBM48|ACC1'], ['g2', 'GH18|ACC2']);
is($prc, 0, 'CZy (dbCAN) hits are parsed') or diag read_file("$pd/log");
is_deeply($genes, {g1 => "GH13_14,CBM48\tstarch", g2 => "GH18\tchitin,peptidoglycan"}, 'CZy: families and their dbCAN substrates per gene');
($prc, $genes, $pd) = parse_genes('ABRc', $target{card}, 'card.parsed.f11.faa', ['g1', 'AAP20891.1|ARO:3000873|TEM-1']);
is($prc, 0, 'ABRc (CARD) hits are parsed') or diag read_file("$pd/log");
is_deeply($genes, {g1 => "TEM.1\tcephalosporin,penam"}, 'ABRc: the CARD name and its drug classes') or diag read_file("$pd/log");
($prc, $genes, $pd) = parse_genes('TCDB', $target{tcdb}, 'tcdb.faa', ['g1', 'gnl|TC-DB|P0A334|1.A.1.1.1']);
is($prc, 0, 'TCDB hits are parsed') or diag read_file("$pd/log");
like($genes->{g1} // '', qr/^1\.A\.1\tThe Voltage-gated Ion Channel \(VIC\) Superfamily\t1\.A\talpha-Type Channels$/, 'TCDB: family, its name, subclass and its name');

# ---------------- installer.sh: install_functional_databases ----------------
my $installer = "$repo/helpers/install/installer.sh";
my $source = read_file($installer);
my $functions = '';
for my $name (qw(die retry_command directory_writable ensure_writable_directory skip_database share_database install_functional_databases)) {
	$source =~ /^(\Q$name\E\(\) \{\n.*?^\}\n)/ms or BAIL_OUT("installer.sh has no function $name");
	$functions .= $1;
}
like($source, qr/^install_sylph_database\ninstall_functional_databases "\$MFdir\/config\.txt"$/m, 'the installer runs the step after the sylph database');
# micromamba: "run -n MF4 CMD ..." runs CMD (with the stand-ins on PATH)
write_file("$bin/micromamba", "#!/bin/bash\n[ \"\$1 \$2 \$3\" = 'run -n MF4' ] || { echo \"unexpected call: \$*\" >&2; exit 2; }\nshift 3\nexec \"\$@\"\n");
chmod 0755, "$bin/micromamba";
my $script = "$root/install_func.sh";
write_file($script, join "\n", 'set -Eeuo pipefail', "MAMBA_E='$bin/micromamba'", "INSTdir='$repo/helpers/install'",
	'REFRESH_DATABASES=${REFRESH:-0}', $functions, 'sleep() { :; }', 'install_functional_databases "$1"', 'echo "status=$?"', '');
sub installer_run {
	my ($cfg, %env) = @_;
	local @ENV{keys %env} = values %env;
	my $o = `bash "$script" "$cfg" 2>&1`;
	return ($? >> 8, $o, downloads());
}
my $dbDir2 = "$root/DBs2";
make_path($dbDir2);
my $config2 = site_config('site2.cfg', $dbDir2);
my ($irc, $iout, @iurls) = installer_run($config2);
is($irc, 0, 'install_functional_databases runs') or diag $iout;
like($iout, qr/status=0/, 'and returns 0');
for my $id (@ids) {
	like($iout, qr/Installing \Q$db{$id}{name} $db{$id}{version}\E in \Q$dbDir2\/Funct\/$db{$id}{folder}\E \(.*\)\. Licence: /,
		"$db{$id}{name} is installed where the config puts it, with its licence");
	is((funcdbs('complete', $id, "$dbDir2/Funct/$db{$id}{folder}"))[0], 0, "$db{$id}{name} is complete");
}
like($iout, qr/KEGG licence terms apply/, 'the KOfam licence note is shown');
($irc, $iout, @iurls) = installer_run($config2);
is(scalar @iurls, 0, 'a second run downloads nothing');
is(scalar(() = $iout =~ /^Using existing .* database in /mg), 7, 'and uses the seven installed databases');
($irc, $iout, @iurls) = installer_run($config2, REFRESH => 1);
like($iout, qr/Installing TCDB current in /, '--refresh-databases installs them again');
ok(scalar(grep { m{/tcdb$} } @iurls), 'and downloads their sources again');

# a key naming another database, an unset key and a failing download do not stop the installer
my $config3 = site_config('site3.cfg', "$root/DBs3", "FOAMhmm_DB\t$root/old/FOAM/FOAM-hmm_rel1.hmm", 'ACL_path_DB');
make_path("$root/DBs3");
($irc, $iout, @iurls) = installer_run($config3, FAKE_WGET_HTML => 'VFDB_setB_pro.fas.gz');
is($irc, 0, 'problems with single databases do not stop the installer') or diag $iout;
like($iout, qr/WARNING: FOAMhmm_DB in config\.txt is \S+FOAM-hmm_rel1\.hmm, not a file named kofam\.hmm.*The KOfam database is not installed\./,
	'a config value naming the old FOAM library is reported and left alone');
like($iout, qr/WARNING: ACL_path_DB is not set in config\.txt; the mobileOG-db database is not installed\./, 'an unset key is reported');
like($iout, qr/WARNING: the VFDB database could not be installed in .*VirDB_path_DB in config\.txt/, 'a failing download is reported');
like($iout, qr/Installing CAZy \(dbCAN\) /, 'and the other databases are installed');
ok(!-e "$root/old/FOAM", 'nothing is written into the folder of the old FOAM library');

done_testing();
