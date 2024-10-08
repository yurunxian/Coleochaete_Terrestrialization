use strict;
use warnings;
use Modern::Perl;
use Array::Utils qw(:all);
use List::MoreUtils qw(:all);

open(IN,"<hmmsearch/$ARGV[0].domtblout") or die();
open(OUT,">Domain_presence/$ARGV[0].txt") or die();
open(RECOMB,">Domain_recombination/$ARGV[0].txt") or die();

my %gene_domain_presence = ();
my %gene_domain_order = ();

while (<IN>) {
	chomp;
	my @tmp = split /\s+/,$_;
	my ($gene,$domain,$start) = ($tmp[0],$tmp[4],$tmp[17]);
#	say join "\t",($gene,$domain,$start);
	if (!$gene or !$domain or !$start) {next}
	if ($tmp[6] > 1e-10) {next}
	push @{$gene_domain_presence{$gene}},$domain;
	$gene_domain_order{$gene}{$start} = $domain;
}

foreach my $gene (sort keys %gene_domain_presence) {
	#report presence
	my @domain = sort @{$gene_domain_presence{$gene}};
	@domain = uniq @domain;
	say OUT $gene,"\t",join(", ",@domain);
	#report recombination
	if (scalar @domain < 2) {next}
	my @recombination = ();
	my @keys = sort keys %{$gene_domain_order{$gene}};
	for (my $i = 0; $i < scalar(@keys)-1; $i++) {
		if ($gene_domain_order{$gene}{$keys[$i]} ne $gene_domain_order{$gene}{$keys[$i+1]}) {
			push @recombination,$gene_domain_order{$gene}{$keys[$i]}."-".$gene_domain_order{$gene}{$keys[$i+1]};
		}else {next}
	}
	if (scalar @recombination >= 1) {
		say RECOMB $gene,"\t",join(", ",@recombination);
	}
}