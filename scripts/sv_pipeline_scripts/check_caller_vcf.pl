#!/usr/bin/env perl
use strict;
use warnings;

# Read uncompressed VCF from stdin; keep valid records byte-for-byte.
my ($caller, $source) = @ARGV;
die "Usage: $0 CALLER SOURCE < input.vcf > checked.vcf\n" unless @ARGV == 2;

sub log_field {
    my ($value) = @_;
    return '.' unless defined($value) && length($value);
    $value =~ s/([\x00-\x20\x7f])/sprintf('\\x%02X', ord($1))/eg;
    return $value;
}

my @fixed_cols = qw(CHROM POS ID REF ALT QUAL FILTER INFO FORMAT);
my ($expected, $line_no, $kept, $rejected) = (0, 0, 0, 0);
while (my $line = <STDIN>) {
    ++$line_no;
    my $body = $line =~ s/\r?\n\z//r;
    my $control = $body =~ /[\x00-\x08\x0a-\x1f\x7f]/;
    if (!$expected) {
        die "$caller $source:$line_no: invalid VCF header (control byte)\n" if $control;
        if ($body !~ /^##/) {
            die "$caller $source:$line_no: missing or invalid #CHROM header\n"
                unless $body =~ /^#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO(?:\tFORMAT(?:\t[^\t]+)*)?\z/;
            $expected = 1 + ($body =~ tr/\t/\t/);
        }
        print $line or die "Writing checked VCF: $!\n";
        next;
    }

    my @fields = split /\t/, $body, -1;
    my $reason;
    if ($control) {
        my @nul_cols = map { $fixed_cols[$_] // 'SAMPLE' }
                       grep { index($fields[$_], "\0") != -1 } 0 .. $#fields;
        $reason = @nul_cols ? 'NUL:' . join(',', @nul_cols) : 'control_byte';
    } elsif (@fields != $expected) {
        $reason = 'column_count:' . scalar(@fields) . "/$expected";
    } elsif (grep { $fields[$_] eq '' } 0 .. $#fields) {
        $reason = 'empty_field';
    } elsif ($fields[1] !~ /\A[0-9]+\z/) {
        $reason = 'invalid_POS';
    }

    if (defined $reason) {
        ++$rejected;
        print STDERR join("\t", 'rejected', $caller, $source, $line_no,
                          map(log_field($_), @fields[0, 1, 2, 6]), $reason), "\n";
    } else {
        ++$kept;
        print $line or die "Writing checked VCF: $!\n";
    }
}
die "$caller $source: missing #CHROM header\n" unless $expected;
close STDOUT or die "Closing checked VCF: $!\n";
print STDERR join("\t", 'summary', $caller, $source, "kept=$kept", "rejected=$rejected"), "\n";
