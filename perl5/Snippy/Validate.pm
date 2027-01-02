package Snippy::Validate;
use strict;
use warnings;
use Exporter 'import';
use Scalar::Util qw(looks_like_number);

our @EXPORT_OK = qw(
  detect_format
  check_file
  check_dir
  check_int
  check_num
  check_prefix
  check_char
);

# Callers may localize this to route errors through their own err() helper.
our $ON_ERROR = sub {
  print STDERR "ERROR: @_\n";
  exit(2);
};

sub _fail {
  $ON_ERROR->(@_);
}

#----------------------------------------------------------------------
# Detect file format using htsfile (with plain-text GenBank/EMBL fallback).
# Scalar context: format string (fasta, fastq, bam, cram, sam, vcf, bcf,
#                 genbank, embl) or undef.
# List context:   ($fmt, $is_compressed) where $is_compressed is true for
#                 gzip/BGZF-compressed text formats (fasta, fastq, vcf, ...).
sub detect_format {
  my($path) = @_;
  return unless defined $path && -e $path && !-d $path && -r $path;

  my $desc = '';
  if (open my $fh, '-|', 'htsfile', $path) {
    $desc = <$fh> // '';
    close $fh;
  }
  chomp $desc;
  $desc =~ s/^.*:\t//;

  my $is_gz = ($desc =~ m/(?:gzip|BGZF)-compressed/i) ? 1 : 0;
  my $fmt;
  if    ($desc =~ m/^BAM\b/)          { $fmt = 'bam';   $is_gz = 0; }
  elsif ($desc =~ m/^CRAM\b/)         { $fmt = 'cram';  $is_gz = 0; }
  elsif ($desc =~ m/^SAM\b/)          { $fmt = 'sam'; }
  elsif ($desc =~ m/^BCF\b/)          { $fmt = 'bcf';   $is_gz = 0; }
  elsif ($desc =~ m/^VCF\b/)          { $fmt = 'vcf'; }
  elsif ($desc =~ m/^FASTQ\b/)        { $fmt = 'fastq'; }
  elsif ($desc =~ m/^FASTA(?!-IDX)\b/){ $fmt = 'fasta'; }
  else {
    # Fallback for GenBank / EMBL (htsfile reports "unknown text")
    if (open my $tfh, '<', $path) {
      my $line = <$tfh>;
      close $tfh;
      if (defined $line) {
        if    ($line =~ m/^LOCUS\b/)  { $fmt = 'genbank'; $is_gz = 0; }
        elsif ($line =~ m/^ID\s+/)    { $fmt = 'embl';    $is_gz = 0; }
        elsif ($line =~ m/^\s*>/)     { $fmt = 'fasta';   $is_gz = 0; }
        elsif ($line =~ m/^\@/)       { $fmt = 'fastq';   $is_gz = 0; }
      }
    }
  }

  return wantarray ? ($fmt, $is_gz) : $fmt;
}

#----------------------------------------------------------------------
# Validate a readable non-directory file, optionally enforcing format(s).
# Pass formats as strings (e.g. 'fasta', 'fastq', 'bam', 'cram', 'sam').
sub check_file {
  my($opt, $path, @allowed) = @_;
  defined($path) && length($path)
    or _fail("Please provide a valid file path for $opt");
  -e $path
    or _fail("File not found for $opt: '$path'");
  !-d $path
    or _fail("Expected a file, not a directory, for $opt: '$path'");
  -r $path
    or _fail("File is not readable for $opt: '$path'");

  return unless @allowed;
  my($fmt, $is_gz) = detect_format($path);
  my %ok = map { lc($_) => 1 } @allowed;
  if (!$fmt || !$ok{$fmt}) {
    my $got = $fmt ? uc($fmt) : 'unknown';
    my $want = join(' or ', map { uc($_) } @allowed);
    _fail("$opt '$path' has format '$got', expected $want");
  }
  return wantarray ? ($fmt, $is_gz) : $fmt;
}

#----------------------------------------------------------------------
# Validate an existing directory (and writability when $writable is true).
sub check_dir {
  my($opt, $path, $writable) = @_;
  defined($path) && length($path)
    or _fail("Please provide a valid directory for $opt");
  -d $path
    or _fail("$opt '$path' is not a directory");
  if ($writable && !-w $path) {
    _fail("$opt '$path' is not writable");
  }
  return $path;
}

#----------------------------------------------------------------------
# Validate an integer within optional inclusive [$min, $max].
sub check_int {
  my($opt, $val, $min, $max) = @_;
  (defined($val) && $val =~ m/^-?\d+$/)
    or _fail("Option $opt must be an integer, got '".($val // 'undef')."'");
  if (defined($min) && $val < $min) {
    _fail("Option $opt must be >= $min, got $val");
  }
  if (defined($max) && $val > $max) {
    _fail("Option $opt must be <= $max, got $val");
  }
  return $val;
}

#----------------------------------------------------------------------
# Validate a finite number within optional [$min, $max] (or ($min, $max]).
sub check_num {
  my($opt, $val, $min, $max, $excl_min) = @_;
  (defined($val) && looks_like_number($val) && $val !~ m/^(?:nan|[-+]?inf)$/i)
    or _fail("Option $opt must be a finite number, got '".($val // 'undef')."'");
  if (defined($min)) {
    if ($excl_min) {
      $val > $min or _fail("Option $opt must be > $min, got $val");
    }
    else {
      $val >= $min or _fail("Option $opt must be >= $min, got $val");
    }
  }
  if (defined($max) && $val > $max) {
    _fail("Option $opt must be <= $max, got $val");
  }
  return $val;
}

#----------------------------------------------------------------------
# Validate a file prefix. When $no_slash is true, disallow '/'.
sub check_prefix {
  my($opt, $val, $no_slash) = @_;
  (defined($val) && length($val))
    or _fail("Please provide a non-empty $opt");
  if ($no_slash) {
    $val =~ m{/}
      and _fail("Option $opt can not contain '/': '$val'");
    $val =~ m/^\.\.?$/
      and _fail("Option $opt can not be '.' or '..'");
  }
  $val =~ m/[\s'"`\$;&|<>(){}\[\]*?!\\]/
    and _fail("Option $opt contains invalid whitespace or shell characters: '$val'");
  return $val;
}

#----------------------------------------------------------------------
# Validate a single-character option value.
sub check_char {
  my($opt, $val) = @_;
  (defined($val) && length($val) == 1)
    or _fail("Option $opt must be a single character, got '".($val // '')."'");
  return $val;
}

1;
