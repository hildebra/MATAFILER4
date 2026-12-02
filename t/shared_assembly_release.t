use strict;
use warnings;
use Test::More;
use File::Path qw(make_path);
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";
use MFTestConfig;
use Mods::WorkflowControl qw(normalise_job_dependencies);

# A terminally empty last member of an assembly group releases the shared assembly. It must not
# start it before the other members registered their reads (MEGAHIT died with "No read inputs
# supplied"), nor wait for an assembly when every member is empty.

our (%AsGrps, %runOptions);
my $main = do { local $/; open my $fh, '<', "$Bin/../MATAF4.pl" or die $!; <$fh> };
my ($body) = $main =~ /(^sub sharedAssemblyReleaseState\b.*?^\})/ms;
die "Missing sub sharedAssemblyReleaseState in MATAF4.pl\n" unless defined $body;
eval $body; die $@ if $@;

my $tmp = tempdir(CLEANUP => 1);
my @members = map { "$tmp/run/s$_/" } 1 .. 3;
make_path(@members);
sub group { %AsGrps = (g => { SeqClnDeps => '', CleanSeqs => {}, AssemblSmplDirs => join('', map {"$_\n"} @members), @_ }) }

$runOptions{loopCount} = 3;
group(SeqClnDeps => '25524604;25524605');
is(sharedAssemblyReleaseState('g'), 'defer', 'loop pass: other members still clean their reads -> defer');

group(CleanSeqs => { s1 => {} });
is(sharedAssemblyReleaseState('g'), 'release', 'reads registered, nothing pending -> release the assembly');

group();
is(sharedAssemblyReleaseState('g'), 'wait', 'no reads registered, members not empty -> stay open, no assembly');

open my $fh, '>', "$_/SMPL.empty" or die $! for @members;
is(sharedAssemblyReleaseState('g'), 'empty', 'every member empty -> close without an assembly');

$runOptions{loopCount} = 0;
group(SeqClnDeps => '101', CleanSeqs => { s1 => {} });
is(sharedAssemblyReleaseState('g'), 'release', 'without -loopTillComplete the assembly waits on the cleaning jobs');

done_testing();
