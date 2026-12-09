package Mods::MappingReference;

# Does a published BAM/CRAM belong to the assembly it is supposed to target?
#
# A hybrid preassembly and its final assembly share one mapping directory, and
# a rebuilt assembly keeps its path and its contig prefix (e.g. sMUCO44s2M12__).
# Completion stones and coverage files cannot tell these apart.  The sequence
# dictionary (@SQ names and lengths) of the alignment can, and reading it from a
# CRAM header is cheap.  The result is cached in "<mapping>-smd.reference.stat":
#
#   line 1: "<size> <mtime>" of the reference (written by the mapping job)
#   line 2: "verified\t<sequences>" once the dictionary was found to match
#
# Only a verified stamp that still names the reference's size and mtime skips
# the dictionary comparison.

use strict;
use warnings;
use Exporter 'import';
use File::Basename qw(dirname basename);

our @EXPORT_OK = qw(
	reference_dictionary alignment_dictionary dictionary_differences
	read_reference_stamp write_reference_stamp mapping_reference_state
);

# One assembly at a time: samples of an assembly group are visited together.
my ($cachedReferenceKey, $cachedReference) = ('', undef);

sub _new_dictionary { return { length => {}, order => [] }; }

sub _add_sequence {
	my ($dictionary, $name, $length, $source) = @_;
	die "Duplicate sequence name '$name' in $source\n"
		if exists $dictionary->{length}{$name};
	$dictionary->{length}{$name} = 0 + $length;
	push @{$dictionary->{order}}, $name;
}

sub _read_fai {
	my ($fai) = @_;
	my $dictionary = _new_dictionary();
	open my $fh, '<', $fai or die "Cannot read $fai: $!\n";
	while (my $line = <$fh>) {
		chomp $line;
		next unless length $line;
		my ($name, $length) = split /\t/, $line, 3;
		die "Malformed FASTA index line in $fai: $line\n"
			unless defined($name) && length($name)
				&& defined($length) && $length =~ /^\d+$/;
		_add_sequence($dictionary, $name, $length, $fai);
	}
	close $fh;
	return $dictionary;
}

# Reads the FASTA itself and writes nothing, so concurrent jobs and the
# controller can use it on a shared assembly without racing on its .fai.
sub _scan_fasta {
	my ($fasta) = @_;
	my $fh;
	if ($fasta =~ /\.gz$/) {
		require IO::Uncompress::Gunzip;
		no warnings 'once';
		$fh = IO::Uncompress::Gunzip->new($fasta, MultiStream => 1)
			or die "Cannot read $fasta: $IO::Uncompress::Gunzip::GunzipError\n";
	} else {
		open $fh, '<', $fasta or die "Cannot read $fasta: $!\n";
	}
	my $dictionary = _new_dictionary();
	my ($name, $length) = (undef, 0);
	while (my $line = <$fh>) {
		if ($line =~ /^>(\S*)/) {
			_add_sequence($dictionary, $name, $length, $fasta) if defined $name;
			($name, $length) = ($1, 0);
			die "FASTA record without a name in $fasta\n" unless length $name;
		} else {
			$line =~ s/\s+//g;
			$length += length $line;
		}
	}
	_add_sequence($dictionary, $name, $length, $fasta) if defined $name;
	close $fh;
	return $dictionary;
}

# Sequence names and lengths of a FASTA, from its .fai when that is at least as
# new as the FASTA, else from the FASTA.
sub reference_dictionary {
	my ($fasta) = @_;
	my @fastaStat = stat($fasta);
	die "Assembly is missing or empty: $fasta\n" unless @fastaStat && $fastaStat[7] > 0;
	my $key = join("\0", $fasta, @fastaStat[1, 7, 9]);
	return $cachedReference if $key eq $cachedReferenceKey;
	my @faiStat = stat("$fasta.fai");
	my $dictionary = (@faiStat && $faiStat[7] > 0 && $faiStat[9] >= $fastaStat[9])
		? _read_fai("$fasta.fai")
		: _scan_fasta($fasta);
	die "Assembly contains no sequences: $fasta\n" unless @{$dictionary->{order}};
	($cachedReferenceKey, $cachedReference) = ($key, $dictionary);
	return $dictionary;
}

# Sequence dictionary of a BAM/CRAM header. Returns (dictionary) or (undef, error).
sub alignment_dictionary {
	my ($alignment, $samtools) = @_;
	$samtools = 'samtools' unless defined($samtools) && length($samtools);
	my $fh;
	unless (open $fh, '-|', $samtools, 'view', '-H', $alignment) {
		return (undef, "cannot run $samtools: $!");
	}
	my $dictionary = _new_dictionary();
	my $duplicate = '';
	while (my $line = <$fh>) {
		next unless $line =~ /^\@SQ\t/;
		chomp $line;
		my ($name) = $line =~ /(?:^|\t)SN:([^\t]+)/;
		my ($length) = $line =~ /(?:^|\t)LN:(\d+)/;
		next unless defined($name) && defined($length);
		if (exists $dictionary->{length}{$name}) { $duplicate ||= $name; next; }
		_add_sequence($dictionary, $name, $length, $alignment);
	}
	my $closed = close $fh;
	return (undef, "$samtools view -H failed (exit status ".($? >> 8).")") unless $closed;
	return (undef, "duplicate sequence name '$duplicate' in the header") if length $duplicate;
	return (undef, 'the header has no sequence dictionary') unless @{$dictionary->{order}};
	return ($dictionary);
}

# Readable differences between an assembly's and a mapping's dictionaries;
# empty when both list the same names with the same lengths.
sub dictionary_differences {
	my ($reference, $alignment, $max) = @_;
	$max ||= 5;
	my @differences;
	for my $name (@{$alignment->{order}}) {
		last if @differences >= $max;
		my $referenceLength = $reference->{length}{$name};
		if (!defined $referenceLength) {
			push @differences, "contig '$name' of the mapping is not in the assembly";
		} elsif ($referenceLength != $alignment->{length}{$name}) {
			push @differences, "contig '$name' has $alignment->{length}{$name} bp in the mapping "
				."but $referenceLength bp in the assembly";
		}
	}
	for my $name (@{$reference->{order}}) {
		last if @differences >= $max;
		push @differences, "assembly contig '$name' is not in the mapping"
			unless exists $alignment->{length}{$name};
	}
	my ($nReference, $nAlignment) = (scalar @{$reference->{order}}, scalar @{$alignment->{order}});
	push @differences, "the mapping has $nAlignment sequences, the assembly $nReference"
		if @differences && $nReference != $nAlignment;
	return @differences;
}

# Returns {size, mtime, verified} or undef. Accepts the literal "\t" written by
# one earlier release between size and mtime.
sub read_reference_stamp {
	my ($stamp) = @_;
	return undef unless -s $stamp;
	open my $fh, '<', $stamp or return undef;
	my $first = <$fh>;
	my $second = <$fh>;
	close $fh;
	return undef unless defined($first) && $first =~ /^(\d+)(?:\s+|\\t)(\d+)\s*$/;
	my %record = (size => 0 + $1, mtime => 0 + $2, verified => 0);
	$record{verified} = 1 if defined($second) && $second =~ /^verified\t\d+\s*$/;
	return \%record;
}

sub write_reference_stamp {
	my ($stamp, $reference, $sequences) = @_;
	my @referenceStat = stat($reference) or die "Cannot stat $reference: $!\n";
	my $temporary = dirname($stamp)."/.".basename($stamp).".$$";
	open my $fh, '>', $temporary or die "Cannot write $temporary: $!\n";
	print {$fh} "$referenceStat[7] $referenceStat[9]\n";
	print {$fh} "verified\t$sequences\n" if defined $sequences;
	close $fh or die "Cannot write $temporary: $!\n";
	rename $temporary, $stamp or do {
		my $error = $!;
		unlink $temporary;
		die "Cannot replace $stamp: $error\n";
	};
	return 1;
}

# Decides whether a published mapping targets the current reference.
#   alignment     BAM/CRAM path ('' or absent when the file was removed)
#   reference     the assembly FASTA
#   stamp         <mapping>-smd.reference.stat
#   samtools      samtools command
#   require_stamp without a readable alignment, a missing or outdated stamp
#                 counts as a mismatch (hybrid preassembly mappings)
# Returns {ok => 0|1, checked => 'stamp'|'header'|'none', reason, warning}.
sub mapping_reference_state {
	my (%args) = @_;
	my ($alignment, $reference, $stamp) = @args{qw(alignment reference stamp)};
	$alignment = '' unless defined $alignment;
	my @referenceStat = stat($reference);
	return { ok => 0, checked => 'none', reason => "the assembly $reference is missing" }
		unless @referenceStat && $referenceStat[7] > 0;
	my $record = read_reference_stamp($stamp);
	my $stampCurrent = $record && $record->{size} == $referenceStat[7]
		&& $record->{mtime} == $referenceStat[9];
	return { ok => 1, checked => 'stamp' } if $stampCurrent && $record->{verified};

	# Without a dictionary only the stamp can speak, and only where it is
	# required (the rule before 4.2.17); elsewhere the mapping is kept.
	my $stampOnly = sub {
		my ($warning) = @_;
		my %state;
		$state{warning} = $warning if defined $warning;
		if ($stampCurrent) {
			@state{qw(ok checked)} = (1, 'stamp');
		} elsif (!$args{require_stamp}) {
			@state{qw(ok checked)} = (1, 'none');
		} else {
			@state{qw(ok checked)} = (0, 'stamp');
			$state{reason} = $record
				? 'its reference stamp names a different assembly file'
				: 'it has no reference stamp';
		}
		return \%state;
	};
	return $stampOnly->() unless length($alignment) && -s $alignment;

	my ($alignmentDictionary, $error) = alignment_dictionary($alignment, $args{samtools});
	return $stampOnly->("could not read the sequence dictionary of $alignment: $error")
		unless $alignmentDictionary;
	my $referenceDictionary = eval { reference_dictionary($reference) };
	return $stampOnly->("could not read the sequence names of $reference: "._error_text($@))
		unless $referenceDictionary;
	my @differences = dictionary_differences($referenceDictionary, $alignmentDictionary, 3);
	return { ok => 0, checked => 'header', reason => join('; ', @differences) } if @differences;

	my %state = (ok => 1, checked => 'header');
	eval { write_reference_stamp($stamp, $reference, scalar @{$referenceDictionary->{order}}); 1 }
		or $state{warning} = "could not record the verified reference in $stamp: "._error_text($@);
	return \%state;
}

sub _error_text {
	my ($error) = @_;
	$error = 'unknown error' unless defined($error) && length($error);
	$error =~ s/\s+$//;
	return $error;
}

1;
