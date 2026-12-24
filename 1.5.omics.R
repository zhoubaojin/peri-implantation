library(openxlsx)
library(tidyverse)
library(ggsci)
library(patchwork)
#-----------------------------------------------
# cross-study 4. mRNA
#-----------------------------------------------

file <- read.xlsx("../resource//WT_EPI EXE samples_FPKM_matrix.xlsx")

sample <- read.xlsx("../resource/sample.xlsx")

sample.rna <- data.frame(c = c("ICM-3.5","Epi-4.5","Epi-5.0_invivo","ExE-5.5_invivo","TE-3.5","TE-4.5","ExE-4.75","ExE-5.5_invivo"),
                         class = c("E3p5_ICM","E4p5_ICM","E5p0_ICM","E5p5_EPI","E3p5_TE","E4p5_TE","E4p75_TE","E5p5_EXE"))



# log2

df.rna <- file %>% 
  gather(sample,fpkm,-X1) %>% 
  mutate(c = str_replace_all(sample,"-\\d$","")) %>% 
  inner_join(sample.rna,by = "c") %>% 
  group_by(class,X1) %>% summarise(fpkm= log2(mean(fpkm +1)))



# log10
load("../resource//mouse.uniprot.function.rda")
df.pro <-read.xlsx("../result/intensity.xlsx",sheet  = "log10")  %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample)  %>% 
  filter(class %in% sample.rna$class) %>%
  left_join(fun$protein,by = c("ID" = "protein")) %>% 
  filter(!is.na(genename)) %>% 
  group_by(genename,class) %>% summarise(intensity = mean(int)) 

ggVennDiagram::ggVennDiagram(list(rna = unique(df.rna$X1),
                                  pro = unique(df.pro$genename)))





#---------
# gene
#---------
df.inner <- data.frame(genename = unique(df.pro$genename))%>% filter(genename %in% df.rna$X1)

df.cor <- data.frame()
for(i in df.inner$genename){
  
  i.pro <- df.pro %>% filter(genename == i)
  df.cross <- df.rna %>% filter(X1 == i) %>% 
    left_join(i.pro,by = "class")
  df.i <- data.frame(genename = i,
                     cor = cor(df.cross$fpkm,df.cross$intensity,method = "pearson"),
                     cor.sp = cor(df.cross$fpkm,df.cross$intensity,method = "spearman"),
                     pvalue = cor.test(df.cross$fpkm,df.cross$intensity,method = "pearson")$p.value,
                     pvalue.sp = cor.test(df.cross$fpkm,df.cross$intensity,method = "spearman")$p.value
  )
  df.cor <- df.cor %>% bind_rows(df.i)
}



# perason
result.cor <- df.cor %>% 
  filter(!is.na(pvalue)) %>% 
  mutate(type = if_else(pvalue <0.05 & cor > 0.5,"positive",
                        if_else(pvalue < 0.05 & cor < -0.5, "negative","none") )) 


p1 <- ggplot(result.cor,aes(x = cor)) +
  geom_histogram(bins = 50,fill = "steelblue3",col = "white") +
  geom_vline(xintercept = c(-0.5,0.5),lty = 3,col = "grey") +
  xlim(-1,1) +
  theme_void()

to.p <- result.cor %>% 
  group_by(type ) %>% summarise(n=n()) %>% mutate(legend = paste0(type," (n=",n,")")) %>% ungroup() %>% 
  left_join(result.cor)

df.lab <- to.p %>% 
  filter(type  != "none") %>% 
  group_by(type) %>% top_n(n = 5,wt = -pvalue)
col <- pal_jama()(3)
p2 <-
  ggplot(to.p,aes(cor,-log10(pvalue.sp),col = legend)) +
  geom_point(aes(size = legend),alpha = 0.25) +
  ggrepel::geom_text_repel(data = df.lab,aes(label = genename),size = 2,show.legend = F) +
  scale_size_manual(values = c(2.5,2,2.5)) +
  scale_color_manual(values = c("steelblue3","grey","orange3"))+
  labs(col = "",size = "",y = expression(-log[10]*'('*italic(P)*'val)'),x = "Pearson correlation") +
  geom_vline(xintercept = c(-0.5,0.5),lty = 3,col = "grey") +
  geom_hline(yintercept = -log10(0.05),lty = 3,col = "grey") +
  xlim(-1,1) +
  theme_classic() +
  guides(color = guide_legend(override.aes = list(alpha = 1)))+
  theme(legend.position = c(0.5,0.8))
p1 /p2 +plot_layout(heights = c(0.1,0.9))
ggsave("../result/1.global/3.mrna-protein.gene.dis.png",width = 4,height = 4)


# spearman
result.cor <- df.cor %>% 
  filter(!is.na(pvalue)) %>% 
  mutate(type = if_else(pvalue.sp <0.05 & cor.sp > 0.5,"positive",
                        if_else(pvalue.sp < 0.05 & cor.sp < -0.5, "negative","none") )) 


p1 <- ggplot(result.cor,aes(x = cor)) +
  geom_histogram(bins = 30,fill = "steelblue3",col = "white") +
  geom_vline(xintercept = c(-0.5,0.5),lty = 3,col = "grey") +
  xlim(-1,1) +
  theme_void()

p3 <-  
  ggplot(result.cor,aes(y = -log10(pvalue.sp))) +
  geom_histogram(bins = 30,fill = "steelblue3",col = "white") +
  geom_hline(yintercept = -log10(0.05),lty = 3,col = "grey") +
  ylim(0,6.5) +
  theme_void()

pb <- ggplot() +theme_minimal()

to.p <- result.cor %>% 
  group_by(type ) %>% summarise(n=n()) %>% mutate(legend = paste0(type," (n=",n,")")) %>% ungroup() %>% 
  left_join(result.cor)

df.lab <- to.p %>% 
  filter(type  != "none") %>% 
  group_by(type) %>% top_n(n = 10,wt = -pvalue.sp) %>% 
  arrange(cor.sp)

col <- pal_jama()(3)
p2 <-
  ggplot(to.p,aes(cor.sp,-log10(pvalue.sp),col = legend)) +
  geom_point(aes(size = legend),alpha = 0.1) +
  ggrepel::geom_text_repel(data = df.lab,aes(label = genename),size = 2.5,show.legend = F) +
  scale_size_manual(values = c(3,2,3)) +
  scale_color_manual(values = c("steelblue3","grey","orange3"))+
  labs(col = "",size = "",y = expression(-log[10]*'('*italic(P)*'val)'),x = "Pearson correlation") +
  geom_vline(xintercept = c(-0.5,0.5),lty = 3,col = "grey") +
  geom_hline(yintercept = -log10(0.05),lty = 3,col = "grey") +
  xlim(-1,1) +
  ylim(0,6.5) +
  theme_classic() +
  guides(color = guide_legend(override.aes = list(alpha = 1)))+
  theme(legend.position = c(0.5,0.8),legend.background = element_blank())
p1 + pb +p2 + p3 +plot_layout(heights = c(0.1,0.9),widths = c(0.9,0.1))

ggsave("../result/1.global/3.mrna-protein.gene.dis.spearman.png",width = 3.5,height = 3.5)



# example gene
test<- to.p %>% 
  filter(type  != "none") 



df.lab <- to.p %>% 
  filter(type  != "none") %>% 
  group_by(type) %>% top_n(n = 10,wt = -pvalue.sp) %>% 
  arrange(cor.sp) %>% mutate(X1 = genename)




i.rna <- df.lab %>% left_join(df.rna ) %>% mutate(genename = X1)
i.cross <- i.rna %>% left_join(df.pro,by = c("class","genename")) 
i.cross$genename <- factor(i.cross$genename,levels = unique(i.cross$genename),ordered = T)

library(ggpubr)
ggplot(i.cross,aes(intensity,fpkm)) +
  stat_cor(method = "spearman",size = 3) +
  geom_smooth(aes(linetype  = type),method = "lm",se = F) +
  geom_point(aes(fill = class),shape = 21,size = 3) +
  ggrepel::geom_text_repel(aes(label = class,col = class),size = 2) +
  scale_linetype_manual(values = c(3,1)) +
  scale_fill_brewer(palette = "Paired") +
  scale_color_brewer(palette = "Paired") +
  facet_wrap(genename ~.,scale ="free") +
  labs(x = expression(log[10]*'(Intensity)'),y = expression(log[2]*'(FPKM)')) +
  theme_classic() +
  theme(strip.background = element_blank(),legend.position = "none")

ggsave("../result/1.global/3.mrna-protein.gene.cor.png",width = 10,height = 10)
ggsave("../result/1.global/3.mrna-protein.gene.cor.pdf",width = 10,height = 10)

#---------
# sample
#---------
to.cor.rna <- df.rna %>%
  filter(X1 %in% df.inner$genename) %>% 
  spread(class,fpkm)  %>% select(-X1,-E4p75_TE)

colnames(to.cor.rna) <- paste0("mRNA-",colnames(to.cor.rna))

to.cor.pro<- df.pro %>% ungroup( )%>% 
  filter(genename %in% df.inner$genename) %>% 
  spread(class,intensity) %>% select(-genename)


colnames(to.cor.pro) <- paste0("protein-",colnames(to.cor.pro))

to.cor <- to.cor.rna %>% bind_cols(to.cor.pro)


df <- cor(to.cor) %>% as.data.frame() %>% 
  select(1:7) %>% 
  slice(8:15)


to.p <- df %>% bind_cols(proteome = row.names(df)) %>% 
  
  gather(transcriptome,cor,-proteome) %>% 
  mutate(transcriptome = str_replace_all(transcriptome,"mRNA-","")) %>% 
  mutate(proteome = str_replace_all(proteome,"protein-",""))

mean(to.p$cor)
to.p %>% filter(proteome==transcriptome)   %>% select(cor) %>% summarise(mean(cor))


ggplot(to.p,aes(proteome,transcriptome)) +
  geom_tile(aes(fill = cor)) +
  geom_text(aes(label = round(cor,2)),size = 3) +
  labs(fill = "Correlation",x = "Proteome",y = "Transcriptome") +
  scale_fill_distiller(palette = "YlGn",direction = 1) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45,hjust = 1),
        axis.line = element_blank(),
        legend.position = "right") 

ggsave("../result/1.global/3.mrna-protein.png",width = 4.5,height = 4)
ggsave("../result/1.global/3.mrna-protein.pdf",width = 4.5,height = 4)

