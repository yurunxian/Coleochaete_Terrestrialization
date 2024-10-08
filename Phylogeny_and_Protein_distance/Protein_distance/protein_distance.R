library("ggplot2")
library("grafify")
library("ggsignif")
library("multcomp")

data <- read.csv("protein_distance.txt",sep="\t")
data1 <- reshape2::melt(data,id.vars='Subgroup',variable.name='Type',value.name = 'Value')

ggplot() + 
  geom_boxplot(data= data1,mapping = aes(x=Type,y=Value),outlier.shape = NA)+coord_flip()+
  geom_hline(mapping=aes(yintercept=2.072),color="green")+
  geom_hline(mapping=aes(yintercept=1.826),color="red")+
  geom_hline(mapping=aes(yintercept=1.540),color="orange")

tukey_result <- TukeyHSD(aov(Value ~ Type, data = data1))

write.table(tukey_result,file="protein_distance.tukey.txt",sep="\t")
