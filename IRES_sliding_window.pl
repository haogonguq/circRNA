#!/usr/bin/perl -w
use strict;
use warnings;

if(@ARGV != 3) {
    print STDERR "Usage: IRES_sliding_window.pl inf outf1(with_primers) outf2(without_primers)\n";
    exit(0);
}

my $window=174;
my $step=87;

my ($inf, $outf1, $outf2)= @ARGV;

my %hash;

open(OUT1, ">$outf1") or die $!;
open(OUT2, ">$outf2") or die $!;
open(IN, $inf) or die "Cannot open $inf\n"; 
while(<IN>){
	if($_=~/^>([^\s]+)/){
		my $id=$1;
		my $seq=<IN>;
		if(exists $hash{$seq}){
			next;
		}
		$hash{$seq}=1;
		chomp($seq);
		my $len=length($seq);
		if($len<=$window){
			if(exists $hash{$seq}){next;}
			print OUT1 ">$id:w01\nCTAGGGCGCGCCAGTCCT".$seq."CGACTCGGACCGATGGTG\n";
			print OUT2 ">$id:w01\n$seq\n";
			$hash{$seq}=2;
		}else{
			my $count=0;
			for(my $i=0; $i<=$len-$window; $i+=$step){
				$count++;

				my $window_seq=substr($seq, $i, $window);
				if(exists $hash{$window_seq}){next;}
				print OUT1 ">$id:w$count\nCTAGGGCGCGCCAGTCCT".$window_seq."CGACTCGGACCGATGGTG\n";
				print OUT2 ">$id:w$count\n$window_seq\n";
				$hash{$window_seq}=2;
			}
		}
	}
}
close IN;
close OUT1;
close OUT2;

