package Mods::WorkflowControl;

use warnings;
use strict;
use IO::Uncompress::Gunzip qw($GunzipError);

use Exporter qw(import);

our @EXPORT_OK = qw(
	advance_loop_window
	overlap_loop_window
	rolling_completed_frontier
	rolling_loop_transition
	priority_outputs_complete
	parse_loop_spec
	should_rerun_locked_window
	final_verification_repeat_guard
	assembly_cores_for_input
	assembly_group_output_dirs
	balanced_parallel_batches
	hybrid_group_ready
	hybrid_package_complete
	hybrid_package_sample_id
	hybrid_local_scratch_gb
	missing_input_files
	normalise_job_dependencies
	append_job_dependencies
	deferred_command_dependencies
	commands_are_lightweight_filesystem
	input_terminal_status
	input_size_changed
	terminal_member_reopen_reason
	startup_lock_removable
	cleaned_primary_libraries_empty
	sample_empty_marker_reason
	reconcile_sample_empty_marker
	cleanup_stage_barrier
	augment_deferred_submission
	source_input_files
	parse_ignored_samples
	sample_base_output_dir
	sample_is_ignored
	workflow_members_match
);

sub balanced_parallel_batches {
	my ($total, $maximum) = @_;
	die 'balanced_parallel_batches requires non-negative total and positive maximum'
		unless (defined($total) && defined($maximum) && $total >= 0 && $maximum > 0
			&& int($total) == $total && int($maximum) == $maximum);
	return [] if ($total == 0);
	my $batch_count = int(($total + $maximum - 1) / $maximum);
	my $base_size = int($total / $batch_count);
	my $remainder = $total % $batch_count;
	return [map { $base_size + ($_ < $remainder ? 1 : 0) } 0 .. $batch_count - 1];
}

sub hybrid_package_sample_id {
	my ($package_dir) = @_;
	return '' unless defined($package_dir) && length($package_dir);
	$package_dir =~ s{/$}{};
	open my $manifest, '<', "$package_dir/package.manifest.tsv" or return '';
	while (my $line = <$manifest>) {
		$line =~ s/[\r\n]+$//;
		if ($line =~ /^sample_id\t(.+)$/) {
			my $sample_id = $1;
			close $manifest;
			return $sample_id;
		}
	}
	close $manifest;
	return '';
}

sub hybrid_local_scratch_gb {
	my (%args) = @_;
	my $assembler_gb = 0 + ($args{assembler_gb} || 0);
	my $preassembly_bytes = 0 + ($args{preassembly_bytes} || 0);
	my $max_depth = 0 + ($args{max_synthetic_depth} || 0);
	die 'hybrid_local_scratch_gb requires non-negative inputs'
		if ($assembler_gb < 0 || $preassembly_bytes < 0 || $max_depth < 0);
	# Synthetic FASTQ is written compressed. Budget one byte per simulated base
	# at the configured depth cap, rounded up, in addition to assembler scratch.
	my $synthetic_gb = $preassembly_bytes * $max_depth / (1024 ** 3);
	$synthetic_gb = int($synthetic_gb) == $synthetic_gb
		? int($synthetic_gb) : int($synthetic_gb) + 1;
	return int($assembler_gb + $synthetic_gb);
}

sub normalise_job_dependencies {
	my (@values) = @_;
	my @pending = @values;
	my @dependencies;
	my %seen;
	while (@pending) {
		my $value = shift @pending;
		if (ref($value) eq 'ARRAY') {
			unshift @pending, @{$value};
			next;
		}
		next unless (defined $value);
		for my $dependency (split /[;,\s]+/, $value) {
			next if ($dependency eq '' || $seen{$dependency}++);
			push @dependencies, $dependency;
		}
	}
	return join(';', @dependencies);
}

sub append_job_dependencies {
	my ($target, @values) = @_;
	die 'append_job_dependencies requires a scalar reference'
		unless (ref($target) eq 'SCALAR');
	${$target} = normalise_job_dependencies(${$target}, @values);
	return ${$target};
}

sub deferred_command_dependencies {
	my (%args) = @_;
	my $submitted = $args{submitted} || [];
	die 'deferred_command_dependencies submitted jobs must be an array reference'
		unless ref($submitted) eq 'ARRAY';
	my $previous = $args{chain_previous} && @{$submitted}
		? $submitted->[-1] : '';
	return normalise_job_dependencies($args{dependencies}, $previous);
}

sub commands_are_lightweight_filesystem {
	my ($commands) = @_;
	return 0 unless defined($commands) && $commands =~ /\S/;
	for my $command (split /[;\r\n]+/, $commands) {
		$command =~ s/^\s+|\s+$//g;
		next if $command eq '' || $command =~ /^#/;
		return 0 if $command =~ /(?:\|\||&&|[|<>`]|\$\()/;
		my ($program) = $command =~ /^(\S+)/;
		return 0 unless defined $program;
		$program =~ s/^'([^']*)'$/$1/; # words built by _shell_command are single-quoted
		$program =~ s{.*/}{};
		return 0 unless $program =~ /^(?:ln|mkdir|touch|rm|sleep|echo)$/;
	}
	return 1;
}

sub input_terminal_status {
	my (%args) = @_;
	my $input_size_mb = 0 + ($args{input_size_mb} || 0);
	my $threshold_mb = 0 + ($args{threshold_mb} || 0);
	die 'input_terminal_status requires non-negative input and threshold sizes'
		if $input_size_mb < 0 || $threshold_mb < 0;
	return 'skipped_empty_input' if $input_size_mb == 0;
	return 'skipped_too_small' if $input_size_mb < $threshold_mb;
	return '';
}

# Input sizes in MB are bytes / 2^20. The completion sentinel stores them as
# JSON with 15 significant digits, so a stored size read back usually differs
# from the same size computed again in its last digits. Sizes count as changed
# only when they differ by at least half a byte.
sub input_size_changed {
	my ($current_mb, $stored_mb) = @_;
	my $difference_bytes = abs((0 + ($current_mb || 0)) - (0 + ($stored_mb || 0)))
		* 1024 * 1024;
	return $difference_bytes >= 0.5 ? 1 : 0;
}

# -rmSmplLocks removes the sample locks that exist when MATAFILER starts (left
# by crashed or cancelled jobs): only on the first visit of each lock file in
# this run, and only if the file is older than the run (run_started, epoch
# seconds). Any other lock lists jobs this run submitted, also for another
# member of the sample's assembly group, and the sample must be skipped while
# they are queued or running. visited (lock => count) is updated in place.
sub startup_lock_removable {
	my (%args) = @_;
	my $first_visit = !$args{visited}{$args{lock}}++;
	return 0 unless $args{remove_locks} && $first_visit;
	my @lock_stat = stat($args{lock});
	return 0 if @lock_stat && defined($args{run_started})
		&& $lock_stat[9] >= $args{run_started};
	return 1;
}

# Why a closed empty (or otherwise skipped) last member of an assembly group
# must be reopened: the last member submits the group's shared work, i.e. the
# assembly and then the binning, which the other members need to close.
# Returns '' when nothing is pending.
sub terminal_member_reopen_reason {
	my (%args) = @_;
	return '' unless $args{last_member} && ($args{group_size} || 0) > 1
		&& $args{assembly_requested};
	return 'shared assembly group has not been released' unless $args{assembly_present};
	return 'assembly-group binning has not been completed'
		if $args{binning_requested} && !$args{binning_complete};
	return '';
}

sub _fastq_file_has_records {
	my ($path) = @_;
	return undef unless defined($path) && -e $path && -s $path;
	my $fh;
	if ($path =~ /\.gz$/i) {
		$fh = IO::Uncompress::Gunzip->new($path, MultiStream => 1);
		return undef unless $fh;
	} else {
		open $fh, '<', $path or return undef;
	}
	my $first_line = <$fh>;
	close $fh;
	return defined($first_line) && $first_line =~ /^\@/ ? 1 : 0;
}

sub cleaned_primary_libraries_empty {
	my ($libraries) = @_;
	die 'cleaned_primary_libraries_empty requires an array reference'
		unless ref($libraries) eq 'ARRAY';
	my $saw_input = 0;
	for my $library (@{$libraries}) {
		next unless ref($library) eq 'HASH';
		my $files = $library->{files} || {};
		my ($r1, $r2, $single) = @{$files}{qw(r1 r2 single)};
		if (defined($r1) && $r1 ne '') {
			return 0 unless defined($r2) && $r2 ne '' && -e $r1 && -e $r2;
			my $r1_has_records = _fastq_file_has_records($r1);
			my $r2_has_records = _fastq_file_has_records($r2);
			return 0 unless defined($r1_has_records) && defined($r2_has_records);
			return 0 if $r1_has_records != $r2_has_records;
			return 0 if $r1_has_records;
			$saw_input = 1;
		}
		if (defined($single) && $single ne '') {
			return 0 unless -e $single;
			my $single_has_records = _fastq_file_has_records($single);
			return 0 unless defined($single_has_records);
			return 0 if $single_has_records;
			$saw_input = 1;
		}
	}
	return $saw_input ? 1 : 0;
}

sub sample_empty_marker_reason {
	my ($sample_root) = @_;
	die 'sample_empty_marker_reason requires sample_root'
		unless defined($sample_root) && length($sample_root);
	my $marker = "$sample_root/SMPL.empty";
	return '' unless -f $marker;
	open my $fh, '<', $marker
		or die "Cannot read sample empty marker $marker: $!\n";
	my $reason = <$fh>;
	close $fh or die "Cannot close sample empty marker $marker: $!\n";
	return '' unless defined($reason);
	$reason =~ s/[\r\n]+$//;
	return $reason eq 'cleaned_primary_reads_empty' ? $reason : '';
}

sub reconcile_sample_empty_marker {
	my (%args) = @_;
	my $sample_root = $args{sample_root};
	die 'reconcile_sample_empty_marker requires sample_root'
		unless defined($sample_root) && length($sample_root);
	my $status = input_terminal_status(
		input_size_mb => $args{input_size_mb},
		threshold_mb => $args{threshold_mb},
	);
	my $marker = "$sample_root/SMPL.empty";
	# A marker written by the primary read cleaner means that the map-resolved
	# source may be large but no assembly input survived filtering. It remains
	# authoritative until a cleaner rerun replaces or clears it.
	return 1 if sample_empty_marker_reason($sample_root) eq 'cleaned_primary_reads_empty';
	if ($status eq '' && (-e $marker || -l $marker)) {
		unlink $marker
			or die "Cannot remove stale nonempty-sample marker $marker: $!\n";
	}
	return (-e $marker || -l $marker) ? 1 : 0;
}

sub cleanup_stage_barrier {
	my (@stages) = @_;
	@stages = @{$stages[0]} if @stages == 1 && ref($stages[0]) eq 'ARRAY';
	my (@dependencies, @blocked);
	for my $stage (@stages) {
		die 'cleanup_stage_barrier stages must be hash references'
			unless ref($stage) eq 'HASH';
		next unless $stage->{required};
		next if $stage->{complete};
		my $stage_dependencies = normalise_job_dependencies($stage->{dependencies});
		if ($stage_dependencies eq '') {
			push @blocked, $stage->{name} || 'unnamed stage';
			next;
		}
		push @dependencies, $stage_dependencies;
	}
	return {
		ready => @blocked ? 0 : 1,
		dependencies => normalise_job_dependencies(@dependencies),
		blocked => \@blocked,
	};
}

sub augment_deferred_submission {
	my (%args) = @_;
	my $mode = $args{qmode} || '';
	my $command = $args{command} || '';
	my $script = defined($args{script}) ? $args{script} : '';
	my $rtag = $args{run_tag} || '';
	my $dependencies = normalise_job_dependencies($args{dependencies});
	return { command => $command, script => $script }
		if ($dependencies eq '' || $mode eq 'bash');
	my @dependencies = split /;/, $dependencies;
	for (@dependencies) { s/^\Q$rtag\E// if ($rtag ne ''); }

	if ($mode eq 'slurm') {
		my $new_dependencies = join(':', @dependencies);
		if ($script =~ /^#SBATCH --dependency=(afterok|afterany):([^\r\n]*)/m) {
			my ($policy, $existing) = ($1, $2);
			my $merged = normalise_job_dependencies(split(/:/, $existing), @dependencies);
			$merged =~ s/;/:/g;
			$script =~ s/^#SBATCH --dependency=(?:afterok|afterany):[^\r\n]*/#SBATCH --dependency=$policy:$merged/m;
		} else {
			$script =~ s/^(#![^\r\n]*\r?\n)/$1#SBATCH --dependency=afterok:$new_dependencies\n/;
		}
	} elsif ($mode eq 'sge') {
		my $new_dependencies = join(',', @dependencies);
		if ($command =~ /-hold_jid\s+(\S+)/) {
			my $existing = $1;
			my $merged = normalise_job_dependencies(split(/,/, $existing), @dependencies);
			$merged =~ s/;/,/g;
			$command =~ s/-hold_jid\s+\S+/-hold_jid $merged/;
		} else {
			$command =~ s/^(qsub\s+)/$1-hold_jid $new_dependencies /;
		}
	} elsif ($mode eq 'lsf') {
		my @existing;
		if ($command =~ /-w\s+"([^"]*)"/) {
			@existing = ($1 =~ /done\(([^)]+)\)/g);
		}
		my $merged = normalise_job_dependencies(@existing, @dependencies);
		my $expression = join(' && ', map { "done($_)" } split(/;/, $merged));
		if ($command =~ /-w\s+"[^"]*"/) {
			$command =~ s/-w\s+"[^"]*"/-w "$expression"/;
		} else {
			$command =~ s/^(bsub\s+)/$1-w "$expression" /;
		}
	} else {
		die "Cannot augment deferred submission for unknown queue mode '$mode'";
	}
	return { command => $command, script => $script };
}

sub _normalise_path {
	my ($path) = @_;
	$path = '' unless (defined $path);
	$path =~ s{\\}{/}g;
	$path =~ s{/+}{/}g;
	$path =~ s{/$}{};
	return $path;
}

sub sample_base_output_dir {
	my ($sample_output, $sample_key) = @_;
	die 'sample_base_output_dir requires a sample output path'
		unless (defined $sample_output && $sample_output ne '');
	die 'sample_base_output_dir requires a sample key'
		unless (defined $sample_key && $sample_key ne '');
	my $path = $sample_output;
	$path =~ s{[\\/]+$}{};
	die "Sample output '$sample_output' does not end in sample directory '$sample_key'"
		unless ($path =~ s{[\\/]\Q$sample_key\E$}{});
	return "$path/";
}

sub parse_ignored_samples {
	my ($value) = @_;
	$value = '' unless (defined $value);
	my %ignored = map { $_ => 1 }
		grep { $_ ne '' }
		map { my $name = $_; $name =~ s/^\s+|\s+$//g; $name }
		split /,/, $value;
	return \%ignored;
}

sub sample_is_ignored {
	my ($ignored, $sample_id) = @_;
	return 0 unless (ref($ignored) eq 'HASH' && defined $sample_id);
	return exists($ignored->{$sample_id}) ? 1 : 0;
}

# Members are compared by sample directory name, not full path: a project
# that was moved or is reached through another mount point keeps its samples,
# and a full-path mismatch here would delete every sample folder.
sub _sample_dir_name {
	my $path = _normalise_path($_[0]);
	$path =~ s{^.*/}{};
	return $path;
}

sub workflow_members_match {
	my ($expected, $actual) = @_;
	return 0 unless (ref($expected) eq 'ARRAY' && ref($actual) eq 'ARRAY');
	my @expected = sort map { _sample_dir_name($_) } @{$expected};
	my @actual = sort map { _sample_dir_name($_) } @{$actual};
	return 0 unless (@expected == @actual);
	for (my $i = 0; $i < @expected; $i++) {
		return 0 if ($expected[$i] ne $actual[$i]);
	}
	return 1;
}

sub assembly_group_output_dirs {
	my ($map, $group_id) = @_;
	die 'assembly_group_output_dirs requires a map' unless (ref($map) eq 'HASH');
	my @dirs;
	for my $sample_key (@{$map->{opt}{smpl_order} || []}) {
		my $sample_group = $map->{$sample_key}{AssGroup};
		$sample_group = $sample_key
			if (!defined($sample_group) || $sample_group eq '-1');
		push @dirs, $map->{$sample_key}{wrdir} if ("$sample_group" eq "$group_id");
	}
	return [@dirs];
}

sub _nonempty_with_optional_gzip {
	my ($path) = @_;
	return 1 if (-s $path);
	return 1 if ($path =~ m{\.gz$} && -s substr($path, 0, -3));
	return 1 if ($path !~ m{\.gz$} && -s "$path.gz");
	return 0;
}

sub hybrid_package_complete {
	my ($package_dir) = @_;
	return 0 unless (defined $package_dir && $package_dir ne '');
	$package_dir =~ s{/$}{};
	return 0 unless (-s "$package_dir/scaffolds.fasta.filt");
	return 0 unless (_nonempty_with_optional_gzip("$package_dir/Coverage.percontig"));
	return 0 unless (_nonempty_with_optional_gzip("$package_dir/Coverage.median.percontig"));
	return 0 unless (-s "$package_dir/mapping.coverage.gz");
	return 0 unless (-s "$package_dir/breakpoints.tsv.gz");
	return 0 unless (-s "$package_dir/package.manifest.tsv");
	open my $manifest, '<', "$package_dir/package.manifest.tsv" or return 0;
	local $/;
	my $manifest_text = <$manifest>;
	close $manifest;
	return 0 unless defined($manifest_text) && $manifest_text =~ /^schema_version\t2$/m;
	return -e "$package_dir/moved.sto" ? 1 : 0;
}

sub hybrid_group_ready {
	my ($complete_packages, $members_without_primary, $target_members) = @_;
	return (0 + $complete_packages) + (0 + $members_without_primary)
		>= (0 + $target_members) ? 1 : 0;
}

sub missing_input_files {
	my (@files) = @_;
	return [grep {
		!defined($_) || $_ eq '' || do {
			my @fileStat = stat($_);
			!@fileStat || $fileStat[7] <= 0;
		}
	} @files];
}

sub source_input_files {
	my ($base_dir, @files) = @_;
	$base_dir = '' unless (defined $base_dir);
	$base_dir =~ s{/$}{};
	return [map {
		my $path = defined($_) ? $_ : '';
		($path eq '' || $path =~ m{^/} || $base_dir eq '') ? $path : "$base_dir/$path";
	} @files];
}

sub advance_loop_window {
	my (%args) = @_;
	my $from = 0 + $args{from};
	my $to = 0 + $args{to};
	my $upper = 0 + $args{upper};
	my $window = 0 + $args{window_size};
	my $initial_loops = 0 + $args{initial_loops};
	die 'advance_loop_window requires a positive window size' unless ($window > 0);

	my $next_from = $to;
	$next_from = $upper if ($next_from > $upper);
	my $next_to = $next_from + $window;
	$next_to = $upper if ($next_to > $upper);
	my $has_window = $next_from < $upper ? 1 : 0;
	return {
		from => $next_from,
		to => $next_to,
		loop_count => $has_window ? $initial_loops : 0,
		reset_index => $next_from - 1,
		has_window => $has_window,
	};
}

sub overlap_loop_window {
	my (%args) = @_;
	my $to = 0 + $args{to};
	my $upper = 0 + $args{upper};
	my $window = 0 + $args{window_size};
	my $submitted = 0 + $args{submitted_jobs};
	my $already_extended = $args{already_extended} ? 1 : 0;
	my $last_pass = $args{last_pass} ? 1 : 0;
	die 'overlap_loop_window requires a positive window size' unless ($window > 0);
	die 'overlap_loop_window requires a non-negative submitted job count'
		unless ($submitted >= 0);

	# A pass using no more than one quarter of a normal sample window is treated
	# as lightly loaded. Keep at least a one-job allowance for small windows.
	my $job_limit = int($window / 4);
	$job_limit = 1 if ($job_limit < 1);
	my $can_extend = !$already_extended && $to < $upper;
	my $light_pass = $submitted > 0 && $submitted <= $job_limit;
	# Always merge the following block into the final allowed pass. This keeps
	# work flowing even when that pass is too busy for the light-pass trigger.
	my $should_extend = $can_extend && ($light_pass || $last_pass);
	my $next_to = $to;
	if ($should_extend) {
		$next_to += $window;
		$next_to = $upper if ($next_to > $upper);
	}
	return {
		to => $next_to,
		extended => $should_extend ? 1 : 0,
		job_limit => $job_limit,
	};
}

sub rolling_loop_transition {
	my (%args) = @_;
	my $from = 0 + $args{from};
	my $to = 0 + $args{to};
	my $upper = 0 + $args{upper};
	my $loop_count = 0 + ($args{loop_count} || 0);
	my $window = 0 + ($args{window_size} || 0);
	die 'rolling_loop_transition requires a valid selected range'
		if $from < 0 || $from > $to || $to > $upper;
	die 'rolling_loop_transition requires non-negative loop and window values'
		if $loop_count < 0 || $window < 0;

	if ($loop_count > 0 && $from < $to) {
		return {action => 'repeat', to => $to};
	}
	if ($window > 0 && $to < $upper) {
		my $next_to = $to + $window;
		$next_to = $upper if $next_to > $upper;
		return {action => 'expand', to => $next_to};
	}
	return {action => 'verify', to => $upper};
}

sub assembly_cores_for_input {
	my (%args) = @_;
	my $input_mb = defined($args{input_mb}) ? 0 + $args{input_mb} : 0;
	my $configured = defined($args{configured_cores})
		? 0 + $args{configured_cores} : 0;
	die 'assembly_cores_for_input requires a non-negative input size'
		unless ($input_mb >= 0);
	die 'assembly_cores_for_input requires non-negative configured cores'
		unless ($configured >= 0);
	return int($configured) if ($configured > 0);

	my ($minimum_mb, $maximum_mb) = (500, 10 * 1024);
	my ($minimum_cores, $maximum_cores) = (8, 48);
	return $minimum_cores if ($input_mb <= $minimum_mb);
	return $maximum_cores if ($input_mb >= $maximum_mb);
	my $scaled = $minimum_cores
		+ ($input_mb - $minimum_mb)
			* ($maximum_cores - $minimum_cores)
			/ ($maximum_mb - $minimum_mb);
	return int($scaled + 0.5);
}

sub parse_loop_spec {
	my ($value) = @_;
	$value = '0' unless (defined $value);
	return {loop_count => 0, window_size => 0} if ($value eq '0');
	if ($value =~ /\A(\d+):(\d+)\z/) {
		my ($loops, $window) = (0 + $1, 0 + $2);
		die '-loopTillComplete requires positive X:Y values'
			unless ($loops > 0 && $window > 0);
		return {loop_count => $loops, window_size => $window};
	}
	# Preserve the historical boolean-style switch, which means six passes over
	# the complete selected range and has no sample windowing.
	return {loop_count => 6, window_size => 0} if ($value eq '1');
	die "Invalid -loopTillComplete value '$value'; expected 0, 1, or X:Y";
}

sub should_rerun_locked_window {
	my (%args) = @_;
	my $active_jobs = 0 + $args{active_jobs};
	my $sample_count = 0 + $args{sample_count};
	my $active_job_threshold = exists $args{active_job_threshold}
		? 0 + $args{active_job_threshold} : 3;
	my $remove_locks = $args{remove_locks} ? 1 : 0;
	die 'should_rerun_locked_window requires a non-negative active job count'
		unless ($active_jobs >= 0);
	die 'should_rerun_locked_window requires a positive sample count'
		unless ($sample_count > 0);
	die 'should_rerun_locked_window requires a non-negative active job threshold'
		unless ($active_job_threshold >= 0);
	return 0 if ($remove_locks || $active_jobs == 0);
	# Use integer arithmetic for the strict one-percent comparison so boundary
	# values such as 10 active jobs among 1,000 samples do not qualify.
	return ($active_jobs <= $active_job_threshold
		|| $active_jobs * 100 < $sample_count) ? 1 : 0;
}

# Every job of a final verification pass leaves the scheduler before the next
# full pass starts, so a job submitted again under the same name in a later
# pass ended without completing its step. Once every job of a pass has been
# submitted max_attempts times, more passes only repeat the same failures.
# pass_jobs holds the job names one pass submitted; attempts (name => count)
# is updated in place, once per name and pass. A job without a name counts as
# new work. max_attempts 0 turns the guard off.
sub final_verification_repeat_guard {
	my (%args) = @_;
	my $attempts = $args{attempts} || {};
	my $max_attempts = defined $args{max_attempts} ? $args{max_attempts} : 3;
	die "final_verification_repeat_guard requires a non-negative integer max_attempts\n"
		unless $max_attempts =~ /^\d+$/;
	my (%pass, $unnamed);
	for my $name (@{$args{pass_jobs} || []}) {
		if (!defined($name) || $name eq '') {
			$unnamed = 1;
			next;
		}
		$pass{$name} = 1;
	}
	$attempts->{$_}++ for keys %pass;
	my @repeated = sort grep { $attempts->{$_} >= $max_attempts } keys %pass;
	my $new_work = $unnamed
		|| grep { $attempts->{$_} < $max_attempts } keys %pass;
	return {
		stop => ($max_attempts > 0 && @repeated && !$new_work) ? 1 : 0,
		repeated => [map { { name => $_, attempts => $attempts->{$_} } } @repeated],
	};
}

sub rolling_completed_frontier {
	my (%args) = @_;
	my $from = 0 + $args{from};
	my $upper = 0 + $args{upper};
	my $window = 0 + ($args{window_size} || 0);
	my $completed = $args{completed} || {};
	die 'rolling_completed_frontier requires a valid selected range'
		if $from < 0 || $upper < $from;
	my $next_from = $from;
	$next_from++ while $next_from < $upper && $completed->{$next_from};
	my $next_to = $upper;
	if ($window > 0) {
		$next_to = $next_from + $window;
		$next_to = $upper if $next_to > $upper;
	}
	return {
		from => $next_from,
		to => $next_to,
		advanced => $next_from - $from,
		finished => $next_from >= $upper ? 1 : 0,
	};
}

sub priority_outputs_complete {
	my ($stages, $checker) = @_;
	$stages ||= [];
	$checker ||= sub {
		my ($path, $kind) = @_;
		return $kind eq 'exists' ? -e $path : -s $path;
	};
	for my $stage (@{$stages}) {
		next unless $stage->{required};
		my $kind = $stage->{kind} || 'nonempty';
		for my $path (@{$stage->{all} || []}) {
			next if !defined($path) || $path eq '';
			return { complete => 0, missing_stage => $stage->{name}, missing => $path }
				unless $checker->($path, $kind, $stage);
		}
		my $alternatives = $stage->{any} || [];
		if (@{$alternatives}) {
			my $present;
			for my $path (@{$alternatives}) {
				next if !defined($path) || $path eq '';
				if ($checker->($path, $kind, $stage)) {
					$present = 1;
					last;
				}
			}
			return {
				complete => 0, missing_stage => $stage->{name},
				missing => join(' or ', @{$alternatives}),
			} unless $present;
		}
	}
	return { complete => 1 };
}

1;
