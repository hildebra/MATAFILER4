package Mods::SampleCompletion;
use strict;
use warnings;

use Digest::SHA qw(sha256_hex);
use Exporter qw(import);
use File::Basename qw(dirname);
use File::Path qw(make_path);
use File::Spec;
use JSON::PP ();

our @EXPORT_OK = qw(
	sample_completion_path completion_request_signature
	completion_component_evidence
	completion_record_needs_refresh
	read_sample_completion write_sample_completion
	invalidate_sample_completion
	collect_cohort_completion cohort_stats_report
);

my $SENTINEL_PREFIX = 'MF4.sentinel.';
my $SCHEMA_NAME = 'MATAFILER.sample-completion';
my $SCHEMA_VERSION = 3;
my $COMPONENT_SCHEMA_NAME = 'MATAFILER.sample-components';
my $COMPONENT_SCHEMA_VERSION = 1;
my $STATS_SCHEMA_NAME = 'MATAFILER.metagstats';
my $STATS_SCHEMA_VERSION = 1;

sub _sample_root {
	my ($root) = @_;
	die "sample completion root is required\n"
		unless defined($root) && length($root);
	my $canonical = File::Spec->canonpath(File::Spec->rel2abs($root));
	my $volume_root = File::Spec->rootdir();
	die "refusing unsafe sample completion root '$root'\n"
		if $canonical eq $volume_root;
	return $canonical;
}

sub sample_completion_path {
	my ($root, $sample) = @_;
	die "sample completion sample id is required\n"
		unless defined($sample) && length($sample);
	die "unsafe sample id '$sample' for completion sentinel\n"
		if $sample =~ m{[\\/\x00]} || $sample eq '.' || $sample eq '..';
	return File::Spec->catfile(
		_sample_root($root), $SENTINEL_PREFIX.$sample.'.json',
	);
}


sub completion_request_signature {
	my ($request) = @_;
	die "completion request must be a hash reference\n"
		unless ref($request) eq 'HASH';
	my $json = JSON::PP->new->canonical(1)->utf8(1)->encode($request);
	return sha256_hex($json);
}

sub _json_codec {
	return JSON::PP->new->canonical(1)->pretty(1)->utf8(1);
}

sub _check_evidence {
	my ($check) = @_;
	my $kind = $check->{kind} || '';
	my ($ok, $matched) = (0, undef);
	if ($kind eq 'exists') {
		$ok = -e $check->{path} ? 1 : 0;
		$matched = $check->{path} if $ok;
	} elsif ($kind eq 'nonempty') {
		$ok = -s $check->{path} ? 1 : 0;
		$matched = $check->{path} if $ok;
	} elsif ($kind eq 'exists_any') {
		($matched) = grep { -e $_ } @{$check->{paths}};
		$ok = defined($matched) ? 1 : 0;
	} elsif ($kind eq 'nonempty_any') {
		($matched) = grep { -s $_ } @{$check->{paths}};
		$ok = defined($matched) ? 1 : 0;
	} elsif ($kind eq 'directory') {
		$ok = -d $check->{path} ? 1 : 0;
	} else {
		die "unknown completion check kind '$kind'\n";
	}
	my %evidence = (ok => $ok);
	if (defined($matched)) {
		$evidence{matched_path} = $matched
			if $kind eq 'exists_any' || $kind eq 'nonempty_any';
		my $size = -s $matched;
		$evidence{size_bytes} = defined($size) ? 0 + $size : 0
			unless -d $matched;
	}
	return \%evidence;
}

sub completion_component_evidence {
	my (%args) = @_;
	my $requested = $args{requested} ? 1 : 0;
	my $applicable = exists($args{applicable}) ? ($args{applicable} ? 1 : 0) : 1;
	my $checks = $args{checks} || [];
	die "completion component checks must be an array reference\n"
		unless ref($checks) eq 'ARRAY';

	my %evidence_checks;
	if ($requested && $applicable) {
		for my $check (@{$checks}) {
			die "completion component check must be a hash reference\n"
				unless ref($check) eq 'HASH';
			my $id = $check->{id} || '';
			die "completion component check id is required\n" if $id eq '';
			die "duplicate completion component check '$id'\n"
				if exists $evidence_checks{$id};
			my $kind = $check->{kind} || '';
			die "completion component check '$id' has no path\n"
				if $kind =~ /^(?:exists|nonempty|directory)$/
					&& (!defined($check->{path}) || $check->{path} eq '');
			die "completion component check '$id' has no candidate paths\n"
				if $kind =~ /^(?:exists_any|nonempty_any)$/
					&& (ref($check->{paths}) ne 'ARRAY' || !@{$check->{paths}});
			my %record = (
				kind => $kind,
				required => exists($check->{required}) ? ($check->{required} ? 1 : 0) : 1,
			);
			$record{path} = $check->{path} if defined($check->{path});
			$record{paths} = [@{$check->{paths}}] if ref($check->{paths}) eq 'ARRAY';
			%record = (%record, %{_check_evidence({%{$check}, kind => $kind})});
			$evidence_checks{$id} = \%record;
		}
	}

	my $complete = 1;
	if ($requested && $applicable) {
		$complete = !grep {
			$evidence_checks{$_}{required} && !$evidence_checks{$_}{ok}
		} keys %evidence_checks;
		$complete = $complete ? 1 : 0;
	}
	my $status = !$requested ? 'not_requested'
		: !$applicable ? 'not_applicable'
		: $complete ? 'complete' : 'incomplete';
	return {
		requested => $requested,
		applicable => $applicable,
		complete => $complete,
		status => $status,
		reason => $args{reason} || '',
		checks => \%evidence_checks,
	};
}

sub _contracts_error {
	my ($record) = @_;
	return 'sentinel contract registry is missing'
		unless ref($record->{contracts}) eq 'HASH';
	my $components = $record->{contracts}{components};
	return 'sentinel component contract is unsupported'
		unless ref($components) eq 'HASH'
			&& ($components->{schema} || '') eq $COMPONENT_SCHEMA_NAME
			&& ($components->{schema_version} || 0) == $COMPONENT_SCHEMA_VERSION;
	my $stats = $record->{contracts}{metagstats};
	return 'sentinel metagStats contract is unsupported'
		unless ref($stats) eq 'HASH'
			&& ($stats->{schema} || '') eq $STATS_SCHEMA_NAME
			&& ($stats->{schema_version} || 0) == $STATS_SCHEMA_VERSION;
	return '';
}
sub _check_required {
	my ($check) = @_;
	return exists($check->{required}) ? ($check->{required} ? 1 : 0) : 1;
}

sub _component_revalidation_projection {
	my ($components) = @_;
	my %projection;
	for my $name (sort keys %{$components || {}}) {
		my $component = $components->{$name};
		next unless ref($component) eq 'HASH';
		my %checks;
		for my $check_name (sort keys %{$component->{checks} || {}}) {
			my $check = $component->{checks}{$check_name};
			next unless ref($check) eq 'HASH' && _check_required($check);
			my %identity = (
				kind => $check->{kind} || '',
				required => 1,
				ok => $check->{ok} ? 1 : 0,
			);
			$identity{path} = $check->{path} if defined($check->{path});
			$identity{paths} = [@{$check->{paths}}]
				if ref($check->{paths}) eq 'ARRAY';
			$checks{$check_name} = \%identity;
		}
		$projection{$name} = {
			requested => $component->{requested} ? 1 : 0,
			applicable => exists($component->{applicable})
				? ($component->{applicable} ? 1 : 0) : 1,
			complete => $component->{complete} ? 1 : 0,
			checks => \%checks,
		};
	}
	return \%projection;
}

sub _metagstats_error {
	my ($stats) = @_;
	return 'sentinel metagStats record is incomplete'
		unless ref($stats) eq 'HASH' && defined($stats->{DIR})
			&& ref($stats->{values}) eq 'HASH'
			&& ref($stats->{families}) eq 'HASH';
	my %allowed_status = map { $_ => 1 } qw(
		not_applicable missing partial complete
	);
	for my $name (sort keys %{$stats->{families}}) {
		my $status = $stats->{families}{$name};
		return "sentinel metagStats family '$name' is malformed"
			if ref($status) || !defined($status) || !$allowed_status{$status};
	}
	return '';
}
sub _completion_record_error {
	my ($record, $expected_components) = @_;
	return 'sentinel outcome record is missing'
		unless ref($record->{outcome}) eq 'HASH'
			&& defined($record->{outcome}{status})
			&& $record->{outcome}{status} ne '';
	my %allowed_status = map { $_ => 1 } qw(
		completed skipped_too_small skipped_empty_input skipped_cleaned_empty
		skipped_sdm_warning
	);
	return "unknown sentinel outcome '$record->{outcome}{status}'"
		unless $allowed_status{$record->{outcome}{status}};
	return 'sentinel component evidence is missing'
		unless ref($record->{components}) eq 'HASH';
	for my $name (sort keys %{$record->{components}}) {
		my $component = $record->{components}{$name};
		return "sentinel component '$name' is malformed"
			unless ref($component) eq 'HASH'
				&& defined($component->{requested}) && $component->{requested} =~ /^(?:0|1)$/
				&& defined($component->{applicable}) && $component->{applicable} =~ /^(?:0|1)$/
				&& defined($component->{complete}) && $component->{complete} =~ /^(?:0|1)$/
				&& ref($component->{checks}) eq 'HASH';
		return "sentinel component '$name' has no completion checks"
			if $component->{requested} && $component->{applicable}
				&& !keys %{$component->{checks}};
		my $failed_required = 0;
		for my $check_name (sort keys %{$component->{checks}}) {
			my $check = $component->{checks}{$check_name};
			return "sentinel component '$name' check '$check_name' is malformed"
				unless ref($check) eq 'HASH'
					&& defined($check->{kind})
					&& $check->{kind} =~ /^(?:exists|nonempty|exists_any|nonempty_any|directory)$/
					&& (!exists($check->{required}) || $check->{required} =~ /^(?:0|1)$/)
					&& defined($check->{ok}) && $check->{ok} =~ /^(?:0|1)$/;
			return "sentinel component '$name' check '$check_name' has a malformed size"
				if exists($check->{size_bytes})
					&& (!defined($check->{size_bytes}) || $check->{size_bytes} !~ /^\d+$/);
			$failed_required = 1 if _check_required($check) && !$check->{ok};
		}
		my $derived_complete = $component->{requested} && $component->{applicable}
			? !$failed_required : 1;
		return "sentinel component '$name' has inconsistent completeness"
			if $component->{complete} != $derived_complete;
		if ($record->{outcome}{status} eq 'completed'
				&& $component->{requested} && $component->{applicable}
				&& !$component->{complete}) {
			return "sentinel says requested component '$name' is incomplete";
		}
	}
	return '' unless defined($expected_components);
	return 'expected component evidence is malformed'
		unless ref($expected_components) eq 'HASH';
	return '' if $record->{outcome}{status} ne 'completed';
	my $stored = JSON::PP->new->canonical(1)->encode(
		_component_revalidation_projection($record->{components}),
	);
	my $current = JSON::PP->new->canonical(1)->encode(
		_component_revalidation_projection($expected_components),
	);
	return 'required workflow component outputs have changed or are missing'
		if $stored ne $current;
	return '';
}

sub completion_record_needs_refresh {
	my ($record, $expected_components) = @_;
	return 1 unless ref($record) eq 'HASH';
	for my $component (values %{$record->{components} || {}}) {
		next unless ref($component) eq 'HASH';
		for my $check (values %{$component->{checks} || {}}) {
			next unless ref($check) eq 'HASH' && $check->{ok};
			next if ($check->{kind} || '') eq 'directory';
			return 1 unless exists($check->{size_bytes});
			return 1 if ($check->{kind} || '') =~ /_any$/
				&& !defined($check->{matched_path});
		}
	}
	return 0 unless ref($expected_components) eq 'HASH';
	for my $name (keys %{$expected_components}) {
		my $expected = $expected_components->{$name};
		my $stored = $record->{components}{$name};
		next unless ref($expected) eq 'HASH' && ref($stored) eq 'HASH';
		for my $check_name (keys %{$expected->{checks} || {}}) {
			my $expected_check = $expected->{checks}{$check_name};
			my $stored_check = $stored->{checks}{$check_name};
			next unless ref($expected_check) eq 'HASH' && ref($stored_check) eq 'HASH';
			my $expected_has_size = exists($expected_check->{size_bytes});
			my $stored_has_size = exists($stored_check->{size_bytes});
			return 1 if $expected_has_size != $stored_has_size;
			return 1 if $expected_has_size
				&& $stored_check->{size_bytes} != $expected_check->{size_bytes};
			my $expected_has_match = exists($expected_check->{matched_path});
			my $stored_has_match = exists($stored_check->{matched_path});
			return 1 if $expected_has_match != $stored_has_match;
			return 1 if $expected_has_match
				&& $stored_check->{matched_path} ne $expected_check->{matched_path};
		}
	}
	return 0;
}
sub read_sample_completion {
	my (%args) = @_;
	my $path = defined($args{path}) && length($args{path})
		? $args{path} : sample_completion_path($args{root}, $args{sample});
	return wantarray ? (undef, 'missing') : undef unless -e $path;
	return wantarray ? (undef, 'empty sentinel') : undef unless -s $path;

	open my $fh, '<:raw', $path
		or return wantarray ? (undef, "cannot read sentinel: $!") : undef;
	local $/;
	my $json = <$fh>;
	close $fh
		or return wantarray ? (undef, "cannot close sentinel: $!") : undef;
	my $record = eval { _json_codec()->decode($json) };
	return wantarray ? (undef, "invalid JSON: $@") : undef
		unless ref($record) eq 'HASH';

	my $error = '';
	if (($record->{schema} || '') ne $SCHEMA_NAME) {
		$error = 'unknown sentinel schema';
	} elsif (($record->{schema_version} || 0) != $SCHEMA_VERSION) {
		$error = 'unsupported sentinel schema version';
	} else {
		$error = _contracts_error($record);
	}
	if ($error eq '' && (!defined($record->{sample}) || $record->{sample} eq '')) {
		$error = 'sentinel sample is missing';
	} elsif ($error eq '' && defined($args{sample}) && $record->{sample} ne $args{sample}) {
		$error = "sentinel belongs to sample '$record->{sample}'";
	} elsif ($error eq '' && (!defined($record->{request_signature})
			|| $record->{request_signature} !~ /^[0-9a-f]{64}$/)) {
		$error = 'sentinel request signature is invalid';
	} elsif ($error eq '' && defined($args{request_signature})
			&& $record->{request_signature} ne $args{request_signature}) {
		$error = 'requested workflow differs from the closed workflow';
	} elsif ($error eq '') {
		$error = _metagstats_error($record->{metagstats});
		$error = _completion_record_error($record, $args{expected_components})
			if $error eq '';
	}
	return wantarray ? (undef, $error) : undef if $error ne '';
	return wantarray ? ($record, '') : $record;
}

sub _compact_components {
	my ($components) = @_;
	my %compact;
	for my $name (sort keys %{$components}) {
		my $component = $components->{$name};
		my %checks;
		for my $check_name (sort keys %{$component->{checks} || {}}) {
			my $check = $component->{checks}{$check_name};
			my %record = (
				kind => $check->{kind},
				ok => $check->{ok} ? 1 : 0,
			);
			$record{required} = 0 unless _check_required($check);
			$record{path} = $check->{path} if defined($check->{path});
			$record{paths} = [@{$check->{paths}}]
				if ref($check->{paths}) eq 'ARRAY';
			$record{matched_path} = $check->{matched_path}
				if defined($check->{matched_path});
			$record{size_bytes} = 0 + $check->{size_bytes}
				if exists($check->{size_bytes});
			$checks{$check_name} = \%record;
		}
		my %record = (
			requested => $component->{requested} ? 1 : 0,
			applicable => $component->{applicable} ? 1 : 0,
			complete => $component->{complete} ? 1 : 0,
			checks => \%checks,
		);
		$record{reason} = $component->{reason}
			if defined($component->{reason}) && $component->{reason} ne '';
		$compact{$name} = \%record;
	}
	return \%compact;
}

sub _compact_metagstats {
	my ($stats) = @_;
	my %families = %{$stats->{families} || {}};
	return {
		DIR => $stats->{DIR},
		values => {%{$stats->{values} || {}}},
		families => \%families,
	};
}

sub _compact_outcome {
	my ($outcome) = @_;
	my $sizes = $outcome->{input_size_mb} || {};
	my %compact = (
		status => $outcome->{status},
		input_size_mb => {
			primary => 0 + ($sizes->{primary} || 0),
			supplementary => 0 + ($sizes->{supplementary} || 0),
			total => 0 + ($sizes->{total} || 0),
		},
	);
	$compact{small_sample_threshold_mb} =
		0 + ($outcome->{small_sample_threshold_mb} || 0)
		if $outcome->{status} eq 'skipped_too_small';
	$compact{cleaned_input_scope} = $outcome->{cleaned_input_scope} || 'primary'
		if $outcome->{status} eq 'skipped_cleaned_empty';
	if ($outcome->{status} eq 'skipped_sdm_warning') {
		my $warning = $outcome->{sdm_warning} || {};
		$compact{sdm_warning} = {
			type => $warning->{type} || '',
			log => $warning->{log} || '',
		};
	}
	return \%compact;
}

sub write_sample_completion {
	my (%args) = @_;
	for my $required (qw(root sample request_signature metagstats components outcome)) {
		die "sample completion $required is required\n"
			unless exists($args{$required}) && defined($args{$required});
	}
	die "sample completion request signature is invalid\n"
		unless $args{request_signature} =~ /^[0-9a-f]{64}$/;
	die "sample completion components must be a hash reference\n"
		unless ref($args{components}) eq 'HASH';
	die "sample completion outcome must contain a status\n"
		unless ref($args{outcome}) eq 'HASH'
			&& defined($args{outcome}{status}) && $args{outcome}{status} ne '';
	my $components = _compact_components($args{components});
	my $metagstats = _compact_metagstats($args{metagstats});
	my $outcome = _compact_outcome($args{outcome});
	my $stats_validation_error = _metagstats_error($metagstats);
	die "invalid sample completion metagStats evidence: $stats_validation_error\n"
		if $stats_validation_error ne '';
	my $validation_error = _completion_record_error({
		components => $components, outcome => $outcome,
	});
	die "invalid sample completion evidence: $validation_error\n"
		if $validation_error ne '';

	my $path = sample_completion_path($args{root}, $args{sample});
	my $directory = dirname($path);
	make_path($directory) unless -d $directory;
	my $record = {
		schema => $SCHEMA_NAME,
		schema_version => $SCHEMA_VERSION,
		contracts => {
			components => {
				schema => $COMPONENT_SCHEMA_NAME,
				schema_version => $COMPONENT_SCHEMA_VERSION,
			},
			metagstats => {
				schema => $STATS_SCHEMA_NAME,
				schema_version => $STATS_SCHEMA_VERSION,
			},
		},
		sample => $args{sample},
		request_signature => $args{request_signature},
		created_epoch => time,
		present_assembly => $args{present_assembly} ? 1 : 0,
		components => $components,
		outcome => $outcome,
		metagstats => $metagstats,
	};
	my $temporary = "$path.tmp.$$";
	my $json = _json_codec()->encode($record);
	open my $fh, '>:raw', $temporary
		or die "cannot write sample completion sentinel $temporary: $!\n";
	print {$fh} $json
		or die "cannot populate sample completion sentinel $temporary: $!\n";
	close $fh
		or die "cannot close sample completion sentinel $temporary: $!\n";
	rename $temporary, $path
		or die "cannot publish sample completion sentinel $path: $!\n";
	return $path;
}

sub invalidate_sample_completion {
	my ($root, $sample) = @_;
	my $sample_root = _sample_root($root);
	return 0 unless -d $sample_root;
	my @paths;
	if (defined($sample) && length($sample)) {
		@paths = (sample_completion_path($sample_root, $sample));
	} else {
		opendir my $dh, $sample_root
			or die "cannot inspect sample completion root $sample_root: $!\n";
		@paths = map { File::Spec->catfile($sample_root, $_) }
			grep { /^\Q$SENTINEL_PREFIX\E.+\.json$/ } readdir($dh);
		closedir $dh
			or die "cannot close sample completion root $sample_root: $!\n";
	}
	my $removed = 0;
	for my $path (@paths) {
		next unless -e $path;
		unlink $path or die "cannot invalidate sample completion sentinel $path: $!\n";
		$removed++;
	}
	return $removed;
}

# Reads the completion record of each sample (names in map order) for the run
# summary. contexts: name => {sentinel, request_signature}, registered when the
# loop visited the sample. Returns {records => {name => record}, open =>
# [[name, reason], ...]}; open samples keep the map order.
sub collect_cohort_completion {
	my (%args) = @_;
	my $contexts = $args{contexts} || {};
	my (%records, @open, %seen);
	for my $name (grep { !$seen{$_}++ } @{$args{samples} || []}) {
		my $context = $contexts->{$name};
		if (!$context) {
			push @open, [$name, 'not visited in this run (locked, ignored or outside -from/-to)'];
			next;
		}
		my ($record, $error) = read_sample_completion(
			path => $context->{sentinel},
			sample => $name,
			request_signature => $context->{request_signature},
		);
		if ($record) {
			$records{$name} = $record;
		} else {
			push @open, [$name, $error eq 'missing' ? 'no completion record' : $error];
		}
	}
	return {records => \%records, open => \@open};
}

# The lines the final message gives about metagStats.txt: written, or why not
# and which samples are still open (at most `limit` of them by name).
sub cohort_stats_report {
	my (%args) = @_;
	my $open = $args{open} || [];
	my $total = $args{total} || 0;
	my $closed = $total - @{$open};
	return "metagStats.txt written for $closed of $total samples: $args{path}\n"
		if $args{written} && !@{$open};
	my $limit = $args{limit} || 10;
	my $text = $args{written}
		? "metagStats.txt written for only $closed of $total samples (-forceWriteStats 1): $args{path}\n"
		: "metagStats.txt NOT written: ".scalar(@{$open})." of $total samples are not closed"
			.($args{kept} ? " (the existing file is from an earlier run)" : '').":\n";
	my $shown = @{$open} > $limit ? $limit : scalar(@{$open});
	$text .= "  $_->[0]: $_->[1]\n" for @{$open}[0 .. $shown - 1];
	$text .= "  ... and ".(@{$open} - $shown)." more\n" if @{$open} > $shown;
	$text .= "Rerun MATAFILER until these samples are closed, or use -forceWriteStats 1 "
		."to write the table for the closed samples only.\n" unless $args{written};
	return $text;
}

1;
