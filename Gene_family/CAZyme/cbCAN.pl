use strict;

my @Coleochaete = ("SAG_26.98","ACOI-2467","ACOI-737","ACOI-2635","UTEX_2790","SAG_32.97","ACOI-2634","ACOI-2636","NIES-3719","UTEX_2785","UTEX_1291","SAG_3.91",
	"UTEX_2784","UTEX_2567","LB422","UTEX_610","SAG_50.90","ACOI-1602","ACOI-45","NIES-4262","ACOI-1849","SAG_110.80","SAG_3.90","SAG_N2022.004","SAG_N2022.005","Helsinki");
foreach my $sp (@Coleochaete) {
	system("run_dbcan CAZyme_annotation --mode protein --output_dir output_0.7/$sp --input_raw_data db/$sp.fa --db_dir ~/dbcan_db/ --threads 20 --methods diamond,hmm --coverage_threshold_dbcan 0.7");
}