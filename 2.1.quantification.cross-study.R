library(tidyverse)
library(openxlsx)

#------------------------------
#
# ratio
#
#------------------------------

sample <- read.xlsx("../resource/sample.xlsx")
file <- read.xlsx("../result/intensity.xlsx",sheet = "log10") 
load("../resource/mouse.uniprot.function.rda")

df.q <- file %>% 
  gather(sample,log ,-ID,-Gene) %>% 
  mutate(intensity = 10^log) %>% 
  left_join(sample) %>% 
  filter(!is.na(Gene))
  

df.ratio <- df.q %>% group_by(Gene,ID,class) %>% summarise(mean = mean(intensity) ) %>% ungroup() %>% 
  filter(class == "Morula" |class == "E3p5_ICM"|class == "E3p5_TE") %>% 
  spread(class,mean) %>% mutate(ICM = log2(E3p5_ICM/Morula) ,TE = log2(E3p5_TE/Morula)) 






##
## cell paper
##

df.cell  <- read.xlsx("../resource/publish//mmc1.xlsx",sheet = "Mouse_log2_normalized_withQC") %>% 
  select(Gene_Name,contains("Mor"),contains("Blast")) %>% 
  mutate(ratio = (Blast_Rep1 +Blast_Rep2 +Blast_Rep3)/3 -(Mor_Rep1  + Mor_Rep2 +Mor_Rep3) /3 )



com.ratio <- df.ratio %>% inner_join(df.cell,by = c("Gene" = "Gene_Name"))

pte <- 
  ggscatter(com.ratio,x= "ratio",y="TE",add = "reg.line",cor.coef = T,
                 color = "#0073C2FF",cor.method = "spearman",alpha = 0.2) +
  
  labs(x = expression(log[2]*'(Blastocyst/Morula)'),
       y = expression(log[2]*'(TE/Morula)'))   +
  theme_classic()


picm <- 
  ggscatter(com.ratio,x= "ratio",y="ICM",add = "reg.line",cor.coef = T,
                  color = "#EFC000FF",cor.method = "spearman",alpha = 0.2) +
  
  labs(x = expression(log[2]*'(Blastocyst/Morula)'),
       y = expression(log[2]*'(ICM/Morula)'))   +
  theme_classic()

pte + picm

ggsave("../result/2.cluster/quantification_qc/comparision.ratio.cell.png",width = 6,height = 3)
ggsave("../result/2.cluster/quantification_qc/comparision.ratio.cell.pdf",width = 6,height = 3)







# tf

df.tf <- com.ratio %>%   
  left_join(fun$protein,by = c("ID"="protein")) %>% 
  filter(!is.na(tf_family ))

p1 <- ggscatter(df.tf,x= "ratio",y="ICM",add = "reg.line",cor.coef = T,color = "tomato",cor.method = "pearson") +
  geom_point(shape =21,size =3,fill ="tomato") +
  geom_text_repel(aes(label = genename),size = 3) +
  geom_vline(xintercept = c(-log2(1.5),log2(1.5)),lty = 3) +
  geom_hline(yintercept = c(-log2(1.5),log2(1.5)),lty = 3) +
  labs(x = expression(log[2]*'(Blastocyst/Morula)'),
       y = expression(log[2]*'(ICM/Morula)'))   

p2 <- ggscatter(df.tf,x= "ratio",y="TE",add = "reg.line",cor.coef = T,color = "steelblue",cor.method = "pearson") +
  geom_text_repel(aes(label = genename),size = 3) +
  geom_point(shape =21,size =3,fill ="steelblue2") +
  geom_vline(xintercept = c(-log2(1.5),log2(1.5)),lty = 3) +
  geom_hline(yintercept = c(-log2(1.5),log2(1.5)),lty = 3) +
  labs(x = expression(log[2]*'(Blastocyst/Morula)'),
       y = expression(log[2]*'(TE/Morula)'))   
p1 +p2
ggsave("../result/2.cluster/quantification_qc//comparision.publish.cell.png",width = 8,height = 4)



#----
# test gene in this study
#----
df.target <- data.frame(Gene ="Carhsp1")

read.xlsx("../result/intensity.xlsx",sheet = "log10") %>% 
  gather(sample,log ,-ID,-Gene) %>% 
  mutate(intensity = 10 ^log) %>% 
  left_join(sample)  %>% 
  filter(Gene %in% df.target$Gene)  %>% 
  ggplot(aes(class,intensity)) +
  geom_point() +
  facet_wrap(ID ~.)






##--------------------------------------------
##
## target version 1
##
##-------------------------------------------
df.target <- data.frame(Gene = c("Pou5f1","Nanog","Cdx2","Gata3","Stat3","Foxo3","Sp110","Klf17"))


df.cell  <- read.xlsx("../resource//publish/mmc1.xlsx",sheet = "Mouse_log2_normalized_withQC") %>% 
  gather(sample,log,-Gene_Name) %>% 
  mutate(intensity = 2 ^ log) %>% 
  mutate(Gene = Gene_Name) %>% 
  filter(Gene %in% df.target$Gene) %>% 
  mutate(class =str_replace_all(sample,"_Rep\\d+$","")) %>% 
  filter(class == "Mor" | class == "Blast") %>% 
  mutate(data = "Zhu et al.")


df.cell.per <- df.cell %>% group_by(Gene) %>% summarise(max = max(intensity)) %>% 
  left_join(df.cell) %>% mutate(per = intensity/max)




df <- read.xlsx("../result/intensity.xlsx",sheet = "log10") %>% 
  gather(sample,log ,-ID,-Gene) %>% 
  mutate(intensity = 10 ^log) %>% 
  left_join(sample)  %>% 
  filter(Gene %in% df.target$Gene) %>% 
  filter(class == "Morula" | class == "E3p5_ICM" |class == "E3p5_TE") %>% 
  mutate(data = "This study")



df.per <- df %>% group_by(Gene) %>% summarise(max = max(intensity)) %>% 
  left_join(df) %>% mutate(per = intensity/max)


to.plot <- df.cell.per %>% bind_rows(df.per)  
to.plot$class <- factor(to.plot$class,levels = unique(to.plot$class),ordered = T)
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)
to.plot <- df.target %>% left_join(to.plot)
to.plot$Gene <- factor(to.plot$Gene,levels = unique(to.plot$Gene),ordered = T)


df.mean <- to.plot %>% group_by(data,Gene,class) %>% summarise(mean = mean(per),sd = sd(per) ) 
#plot.mean <-  data.frame(class = c("Mor","Blast","Morula","ICM","TE") ) %>% left_join(df.mean)
plot.mean <- df.mean
plot.mean$class <- factor(plot.mean$class,levels = unique(plot.mean$class),ordered = T)
plot.mean <- df.target %>% left_join(plot.mean)
plot.mean$Gene <- factor(plot.mean$Gene,levels = unique(plot.mean$Gene),ordered = T)


ggplot(to.plot,aes(class,per,fill = data))+
  geom_bar(data = plot.mean,aes(class,mean),stat = "identity",col = "black",width = 0.8) +
  geom_errorbar(data = plot.mean,aes(x = class,y= mean,ymax = mean +sd, ymin = mean -sd),width = 0.5) +
  geom_jitter(shape = 21,size =2,width = 0.1) +
  scale_fill_brewer(palette = "Set1")+
 # ggsci::scale_fill_jco() +
  scale_y_continuous(expand = expansion(mult = c(0,0.1)),n.breaks = 3) +
  facet_wrap( . ~ Gene,scales = "free",nrow = 1)  +
  stat_compare_means(
    comparisons = list(c("Mor","Blast"),
                       c("Morula","E3p5_ICM"),
                       c("Morula","E3p5_TE")),
    label = "p.signif",method = "t.test") +
  
  labs(fill = "",y = "Relative intensity") +
  theme_bw() +
  theme(legend.position = "right",
        strip.background.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60,hjust = 1))

ggsave("../result/2.cluster/quantification_qc//marker.png",width = 15,height = 3)
ggsave("../result/2.cluster/quantification_qc//marker.pdf",width = 15,height = 3)



#-------
# sox2
#-------


df.target <- data.frame(Gene = c("Sox2"))



df <- read.xlsx("../result/intensity.xlsx",sheet = "log10") %>% 
  gather(sample,log ,-ID,-Gene) %>% 
  mutate(intensity = 10 ^log) %>% 
  left_join(sample)  %>% 
  filter(Gene %in% df.target$Gene) %>% 
  filter(class == "Morula" | class == "E3p5_ICM" |class == "E3p5_TE") %>% 
  mutate(data = "This study")



df.per <- df %>% group_by(Gene) %>% summarise(max = max(intensity)) %>% 
  left_join(df) %>% mutate(per = intensity/max)


to.plot <- df.per # %>% bind_rows(df.per)  
to.plot$class <- factor(to.plot$class,levels = unique(to.plot$class),ordered = T)
to.plot$data <- factor(to.plot$data,levels = unique(to.plot$data),ordered = T)
to.plot <- df.target %>% left_join(to.plot)
to.plot$Gene <- factor(to.plot$Gene,levels = unique(to.plot$Gene),ordered = T)


df.mean <- to.plot %>% group_by(data,Gene,class) %>% summarise(mean = mean(per),sd = sd(per) ) 
#plot.mean <-  data.frame(class = c("Mor","Blast","Morula","ICM","TE") ) %>% left_join(df.mean)
plot.mean <- df.mean
plot.mean$class <- factor(plot.mean$class,levels = unique(plot.mean$class),ordered = T)
plot.mean <- df.target %>% left_join(plot.mean)
plot.mean$Gene <- factor(plot.mean$Gene,levels = unique(plot.mean$Gene),ordered = T)


ggplot(to.plot,aes(class,per))+
  geom_bar(data = plot.mean,aes(class,mean),stat = "identity",col = "black",width = 0.6,fill = "steelblue") +
  geom_errorbar(data = plot.mean,aes(x = class,y= mean,ymax = mean +sd, ymin = mean -sd),width = 0.5) +
  geom_jitter(shape = 21,size =2,width = 0.1,fill = "steelblue") +
#  scale_fill_brewer(palette = "Set1")+
  # ggsci::scale_fill_jco() +
  scale_y_continuous(expand = expansion(mult = c(0,0.1)),n.breaks = 2) +
  facet_wrap( . ~ Gene,scales = "free",nrow = 1)  +
  stat_compare_means(
    comparisons = list(
                       c("Morula","E3p5_ICM"),
                       c("Morula","E3p5_TE")),
    label = "p.signif",method = "t.test") +
  
  labs(y = "Relative intensity") +
  theme_classic() +
  theme(legend.position = "right",
        strip.background.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60,hjust = 1))

ggsave("../result/2.cluster/quantification_qc/marker.sox2.pdf",width = 3,height = 3)
ggsave("../result/2.cluster/quantification_qc/marker.sox2.png",width = 3,height = 3)
