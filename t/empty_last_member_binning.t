use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";
use Mods::Subm qw(add2SampleDeps);
use Mods::WorkflowControl qw(normalise_job_dependencies);

# The last map member of an assembly group submits the group's binning, and
# every member needs that binning to close. In a 355-sample run, three groups
# had an empty last member: it was closed as too small before reaching the
# binning step, so the binning never ran and 17 members stayed open without any
# job. This runs the real branch of MATAF4.pl that now lets an empty last member
# submit the binning, with recording stand-ins for the scheduler calls.

sub read_file { open my $fh, '<', $_[0] or die $!; local $/; return <$fh>; }
my $source = read_file("$Bin/../MATAF4.pl");
my ($block) = $source =~ /^(\t\tif \(\$calcBinning && \$efinAssLoc .*?^\t\t\}\n)\t\tif \(\$releaseSharedAssembly\) \{/ms;
ok(defined $block, 'the empty-last-member binning branch precedes the shared-assembly release')
	or BAIL_OUT('cannot locate the branch in MATAF4.pl');
my ($deferSub) = $source =~ /(^sub deferLoopProducerWave \{.*?^\})/ms;
ok(defined $deferSub, 'the loop deferral helper is found') or BAIL_OUT('no deferLoopProducerWave');

# The variables the branch reads, as in the MATAF4 sample loop.
my ($calcBinning, $efinAssLoc, $cAssGrp, $curSmpl, $jdep, $cleanedEmpty);
my ($smplLockF, $smplTmpDir, $nodeSpTmpD, $finAssLoc, $BinningOut, $JNUM, $QSBoptHR);
my (%AsGrps, %MFopt, %MFconfig, %runOptions, @sampleDeps, @smplIDs, @events);
my $finalizeEmptySample = sub { push @events, {job => 'finalize-empty', @_}; };
sub submitGenomeBinner {
	push @events, {job => 'binning', args => [@_], deps => $AsGrps{$_[3]}{BinDeps}};
	return 'run400';
}
sub MFnext { push @events, {job => 'sample-end'}; }
sub loop2C_check {}
eval $deferSub; die $@ if $@;

sub run_branch {
	my (%state) = @_;
	($calcBinning, $efinAssLoc) = @state{qw(calc_binning assembly_present)};
	$runOptions{loopCount} = $state{loop_pass} ? 1 : 0;
	%AsGrps = (g => {CntAimAss => 3, MapDeps => $state{map_deps} // '',
		BinDeps => $state{bin_deps} // ''});
	($cAssGrp, $curSmpl, $jdep, $cleanedEmpty) = ('g', 'm54NC', 'EMPTY_DO_NEXT', 0);
	($smplLockF, $smplTmpDir, $nodeSpTmpD) = ('/out/m54NC/LOGandSUB/lock', '/scratch/m54NC/', '/node/m54NC');
	($finAssLoc, $BinningOut) = ('/out/AssmblGrp_g/metag/scaffolds.fasta.filt',
		'/out/AssmblGrp_g/metag/Binning/SCGB/m54NC');
	@smplIDs = qw(m54s1 m54s2 m54NC);
	%MFopt = (DoMetaBat2 => 5, useBinnerScratch => 1);
	%MFconfig = (silent => 1);
	(@sampleDeps, @events) = ();
	my $fellThrough = 0;
	my $printed = '';
	{
		open my $capture, '>', \$printed or die $!;
		local *STDOUT = $capture;
		eval "for (1) { $block \$fellThrough = 1; }"; die $@ if $@;
	}
	return {fell_through => $fellThrough, printed => $printed};
}

# Mapping and ContigStats of the members are done: the binning is submitted.
my $result = run_branch(calc_binning => 5, assembly_present => 1, loop_pass => 1);
my ($binner) = grep { $_->{job} eq 'binning' } @events;
ok($binner, 'an empty last member submits the group binning');
is_deeply($binner->{args}, ['/scratch/m54NC/', '/out/AssmblGrp_g/metag/scaffolds.fasta.filt',
	'/out/AssmblGrp_g/metag/Binning/SCGB/m54NC', 'g', 'm54NC'],
	'with the group assembly, the binning path the members check and the last member ID');
like($result->{printed}, qr/binning of assembly group g from its empty last member m54NC/,
	'the controller says so');
my ($finalizer) = grep { $_->{job} eq 'finalize-empty' } @events;
is($finalizer->{input_dependency}, 'run400',
	'the member stays open until the binning job ended (no placeholder dependency)');
is_deeply(\@sampleDeps, ['run400'], 'the binning job goes into the sample lock');
ok(!$result->{fell_through}, 'the sample loop moves on');

# Members submitted mapping or ContigStats in this loop pass: wait for them.
$result = run_branch(calc_binning => 5, assembly_present => 1, loop_pass => 1, map_deps => 'run300');
ok(!(grep { $_->{job} eq 'binning' } @events), 'pending member jobs defer the binning in a loop pass');
ok(!(grep { $_->{job} eq 'finalize-empty' } @events), 'the empty member stays open while deferred');
is_deeply(\@sampleDeps, ['run300'], 'the next pass waits for the pending member jobs');
ok(!$result->{fell_through}, 'a deferral also moves the loop on');

# Without -loopTillComplete the binner is submitted at once, behind those jobs.
$result = run_branch(calc_binning => 5, assembly_present => 1, loop_pass => 0, bin_deps => 'run301');
($binner) = grep { $_->{job} eq 'binning' } @events;
is($binner->{deps}, 'run301', 'outside a loop the binning job depends on the pending ContigStats jobs');

# Nothing to do here: the branch leaves the sample to the code after it.
$result = run_branch(calc_binning => 0, assembly_present => 1, loop_pass => 1);
ok($result->{fell_through} && !@events, 'finished binning: the empty member is finalized as before');
$result = run_branch(calc_binning => 5, assembly_present => 0, loop_pass => 1);
ok($result->{fell_through} && !@events,
	'no shared assembly yet: the release branch after it handles the group');

done_testing;
