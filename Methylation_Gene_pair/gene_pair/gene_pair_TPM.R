library(ggplot2)

data <- read.csv("gene_pair.TPM.txt",sep="\t",head=TRUE)
ggplot()+geom_boxplot(data=data,aes(x = class, y = log(TPM,2), fill = stress))+
  scale_x_discrete(limits=as.character(c("nonpair_CK","nonpair_HT","nonpair_CD","nonpair_DE","nonpair_HL","nonpair_UV","convergent_CK","convergent_HT","convergent_CD","convergent_DE","convergent_HL","convergent_UV","parallel_CK","parallel_HT","parallel_CD","parallel_DE","parallel_HL","parallel_UV","divergent_CK","divergent_HT","divergent_CD","divergent_DE","divergent_HL","divergent_UV")))


data <- read.csv("gene_pair.TPM.txt",sep="\t",head=TRUE)
ggplot()+geom_boxplot(data=data,aes(x = class_all, y = log(TPM,2), fill = Type))



data <- read.csv("gene_pair.TPM.ratio.txt",sep="\t",head=TRUE)
ggplot()+geom_histogram(data=data,aes(y = abs(log(ratio+1,2)), fill = Type))+xlim(0,3000)

ggplot()+geom_boxplot(data=data,aes(x = Type, y = ratio, fill = Type),outlier.colour = NA)+
  scale_x_discrete(limits=as.character(c("random","parallel","convergent","divergent")))
ggplot()+geom_violin(data=data,aes(x = class_all, y = log(ratio,2), fill = Type))



data <- read.csv("gene_pair.frequency.txt",sep="\t",head=TRUE)
ggplot()+geom_line(data=data,aes(x=x,y = freq, color = type))+
  geom_hline(yintercept=0.132)+
  geom_hline(yintercept=0.162)+
  geom_hline(yintercept=0.028)+
  geom_hline(yintercept=0.677)
