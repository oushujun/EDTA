#!/usr/bin/env perl
use warnings;
use strict;

my $usage = "\tUsage: perl fasta_id_stats.pl [-cache <stats file>] <genome.fa>\n\n" .
	"Count the records and the distinct sequence IDs of a FASTA file.\n" .
	"Output (one line, tab separated): records<TAB>unique\n\n" .
	"The file is read in chunks, so a genome written as one line per chromosome\n" .
	"never has to fit in memory and nothing is copied into a pipe. GNU grep\n" .
	"treats '\\>' as a word boundary rather than a FASTA header, so the old\n" .
	"grep-based checks matched every line of such a genome and pushed it, whole,\n" .
	"through wc and sort.\n\n" .
	"With -cache the counts are stored next to the genome and reused while size\n" .
	"and modification time stay the same. Delete that file to force a recount.\n";

my $cache = '';
my @files;
while (my $arg = shift @ARGV){
	if ($arg eq '-cache'){
		$cache = shift @ARGV // die $usage;
		} elsif ($arg eq '-h' or $arg eq '--help'){
		print $usage;
		exit;
		} else {
		push @files, $arg;
		}
	}
die $usage unless @files == 1;
my $file = $files[0];

my @stat = stat($file) or die "ERROR: cannot stat $file: $!\n";
my ($size, $mtime) = ($stat[7], $stat[9]);

# A cached answer is only trusted for the very same file.
if ($cache ne '' and open(my $cfh, '<', $cache)){
	my $line = <$cfh>;
	close $cfh;
	chomp $line if defined $line;
	my ($records, $unique, $c_size, $c_mtime) = split /\t/, $line // '';
	if (defined $c_mtime and defined $c_size and $c_size == $size and $c_mtime == $mtime){
		print STDERR "Reusing cached sequence statistics from $cache ($records records, $unique IDs).\n";
		print "$records\t$unique\n";
		exit;
		}
	}

open(my $fh, '<:raw', $file) or die "ERROR: cannot open $file: $!\n";

my $chunk = 8 * 1024 * 1024; # read size; only one chunk is held in memory
my $settle = 1024;           # a header this close to the end of a chunk waits for the next round
my $id_max = 1000;           # longest ID kept for the duplicate test

my $records = 0;
my $unique = 0;
my %seen;
my $carry = "\n"; # every record header starts after a newline, including the first one

while (1){
	my $n = sysread($fh, my $buf, $chunk);
	die "ERROR: read failed on $file: $!\n" unless defined $n;
	last if $n == 0;

	my $data = $carry . $buf;
	my $len = length $data;
	my $limit = $len - $settle;
	my $pos = 0;
	while ($limit > 0){
		my $i = index($data, "\n>", $pos);
		last if $i < 0 or $i >= $limit;
		my $id = substr($data, $i + 2, $id_max);
		$id =~ s/\s.*//s;
		$records++;
		$unique++ unless $seen{$id}++;
		$pos = $i + 2;
		}
	$carry = $len >= $settle ? substr($data, -$settle) : $data;
	}
close $fh;

# Count what is left in the carry-over; those headers were never settled.
my $pos = 0;
while ((my $i = index($carry, "\n>", $pos)) >= 0){
	my $id = substr($carry, $i + 2, $id_max);
	$id =~ s/\s.*//s;
	$records++;
	$unique++ unless $seen{$id}++;
	$pos = $i + 2;
	}

if ($cache ne ''){
	open(my $cfh, '>', $cache) or die "ERROR: cannot write $cache: $!\n";
	print $cfh "$records\t$unique\t$size\t$mtime\n";
	close $cfh or die "ERROR: cannot write $cache: $!\n";
	}
print "$records\t$unique\n";
