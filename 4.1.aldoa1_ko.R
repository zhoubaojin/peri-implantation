library(openxlsx)
library(tidyverse)
library(patchwork)
library(ggrepel)
library(ropls)


df.id.name <-read_delim("../resource/ko_mrna/gene_tpm_annotation.xls") %>% 
  mutate(ENSEMBL = str_sub(start = 1,end = 18,ID)) %>% 
  dplyr::select(ID,ENSEMBL,genename,description,kegg_pathway,contains("go_"),tf_family)




#col.cell <- RColorBrewer::brewer.pal(4,"Paired")

col.cell <- c("#FB9A99","#A6CEE3" ,"#E31A1C","#1F78B4"  )
names(col.cell) <- c("ICM-KO","ICM-WT","TE-KO","TE-WT")
col.annot <- list(Type = col.cell)

#-------
# QC
#-------


df.tpm <- read_delim("../../../RNA_ALDOA_KO/report/data/1.identification/gene_tpm_matrix.xls")




# coorelation 

to.cor <- df.tpm %>% gather(sample,int,-ID) %>% mutate(log = log2(int +1)) %>% 
  select(-int) %>% spread(sample,log) %>% select(-ID) %>% as.matrix()


df.cor <- cor(to.cor) %>% as.data.frame() 


annot.sample <- data.frame(Type =c(rep("ICM-KO",3),
                                rep("TE-KO",3),
                                rep("ICM-WT",3),
                                rep("TE-WT",3)))

row.names(annot.sample) <- colnames(df.cor)


heatcol <- colorRampPalette(c("yellow","orange","red3"))(100)

p <- pheatmap::pheatmap(df.cor,display_numbers =T,annotation_names_col = F,annotation_names_row = F,border_color = NA,
                        clustering_method = "complete",
                   show_rownames = F,show_colnames = F,
                   treeheight_row = 20,treeheight_col = 20,
                   annotation_row = annot.sample,
                   annotation_col = annot.sample,
                   annotation_colors = col.annot,
                   color = heatcol)

pp <- ggplotify::as.ggplot(p)

ggsave(pp,file = "../result/4.aldoa1/ko_cor.png",width = 5,height = 4)
ggsave(pp,file = "../result/4.aldoa1/ko_cor.pdf",width = 5,height = 4)









# qc2 pca


to.pca <- df.tpm %>% gather(sample,int,-ID) %>% 
  mutate(log = log2(int +1)) %>% 
  select(ID,sample,log) %>% 
  spread(ID,log) 


df <- to.pca %>% select(-sample) %>% as.data.frame()
row.names(df) <- to.pca$sample

pca <- opls(df,crossvalI = nrow(to.pca),predI = 3)

r2x <- pca@summaryDF[, "R2X(cum)"]

scorex <- round(pca@modelDF$R2X[1]*100,2)
scorey <- round(pca@modelDF$R2X[2]*100,2)
df.score <- data.frame(sample = rownames(pca@scoreMN),
                       p1 = pca@scoreMN[,"p1"],
                       p2 = pca@scoreMN[,"p2"]) %>%
  
  mutate(class = str_replace(sample,"-\\d$","")) %>% 
  mutate(group = str_match(class,"\\w+$")) %>% 
  mutate(treat = as.character(str_match(class,"ko"))) %>% 
  mutate(treat = if_else(is.na(treat) ,"WT","KO")) %>% 
  mutate(newgroup = paste0(group,"-",treat))



library(ggsci)

df.mean <- df.score %>% group_by(newgroup) %>% summarise(p1=mean(p1),p2 = mean(p2))


ggpubr::ggscatter(df.score,x = "p1",y = "p2",fill = "newgroup",ellipse = T)+#,ellipse.type = "convex") +
  
  stat_ellipse(aes(p1,p2),geom = "polygon",fill = NA,lty = 2,col = "grey",type = "norm") +
  geom_text_repel(data = df.mean,aes(p1,p2,label = newgroup)) +  
  geom_hline(yintercept = 0, colour = "gray",lty = 2) +
  geom_vline(xintercept = 0, colour = "gray",lty = 2) +
  geom_point(aes(fill = newgroup),shape = 21,size =4) +
  labs(x = paste0("PC1(",scorex,"%)"),y = paste0("PC2(",scorey,"%)"),col = "",fill = "") +
  scale_fill_manual(values = col.cell) +
  theme_classic() +
  theme(
    legend.position = "none")

ggsave(file = paste0("../result/4.aldoa1/ko_pca.pdf"),width = 3.5,height = 3.5)
ggsave(file = paste0("../result/4.aldoa1/ko_pca.png"),width = 3.5,height = 3.5,dpi = 300)




#----------------
#
# combine pca of deveploment
#
#----------------


df <- openxlsx::read.xlsx("../resource//WT_EPI EXE samples_FPKM_matrix.xlsx") 



df.q.rna <- df %>% 
  gather(sample,fpkm,-X1) %>% 
  filter(fpkm > 0) %>%  
  mutate(class = as.character(str_replace_all(sample,"-\\d$",""))) %>% 
  mutate(time = as.numeric(str_match(class,"\\d\\.\\d"))) %>% 
  mutate(cate = as.character(str_match(class,"^\\w\\w")))  %>% 
  mutate(cate = if_else(cate == "IC","ICM-EPI",
                        if_else(cate == "Ep","ICM-EPI","TE-EXE")))


length(unique(df.q.rna$sample))
unique(df.q.rna$class)


# filter
count.id <- df.q.rna %>% group_by(X1) %>% summarise(n = n()) %>% filter(n > 6)
 

to.pca <- df.q.rna %>% mutate(log = log2(fpkm+1)) %>% filter(X1 %in% count.id$X1) %>% 
  select(X1,sample,log) %>% spread(X1,log)

df <- to.pca %>% select(-sample) %>% as.data.frame()
row.names(df) <- to.pca$sample

df[is.na(df)] <- 0
pca <- opls(df,crossvalI = nrow(to.pca),predI = 3)

r2x <- pca@summaryDF[, "R2X(cum)"]

scorex <- round(pca@modelDF$R2X[1]*100,2)
scorey <- round(pca@modelDF$R2X[2]*100,2)

df.score <- data.frame(sample = rownames(pca@scoreMN),
                       p1 = pca@scoreMN[,"p1"],
                       p2 = pca@scoreMN[,"p2"]) %>%
  
  mutate(class = str_replace(sample,"-\\d$","")) %>% 
  mutate(lineage = str_replace(class,"-.+","")) %>% 
  mutate(lineage = if_else(lineage == "TE" | lineage == "ExE","TE-EXE","ICM-EPI"))



df.mean <- df.score %>% group_by(class) %>% summarise(p1=mean(p1),p2 = mean(p2))


StatChull <- ggproto("StatChull", Stat,
                     compute_group = function(data, scales) {
                       data[chull(data$x, data$y), , drop = FALSE]
                     },
                     
                     required_aes = c("x", "y")
)

stat_chull <- function(mapping = NULL, data = NULL, geom = "polygon",
                       position = "identity", na.rm = FALSE, show.legend = NA, 
                       inherit.aes = TRUE, ...) {
  layer(
    stat = StatChull, data = data, mapping = mapping, geom = geom, 
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, ...)
  )
}
#p.1 <-
ggpubr::ggscatter(df.score,x = "p1",y = "p2",fill = "class",ellipse = T,ellipse.type = "convex") +
  
  stat_ellipse(aes(p1,p2),geom = "polygon",fill = NA,lty = 2,col = "grey",type = "norm") +
  stat_chull(aes(fill = lineage),alpha = 0.1) +
  #stat_ellipse(aes(p1,p2,fill = lineage),geom = "polygon",,lty = 2,type = "norm",) +
  geom_text_repel(data = df.mean,aes(p1,p2,label = class)) +  
  geom_hline(yintercept = 0, colour = "gray",lty = 2) +
  geom_vline(xintercept = 0, colour = "gray",lty = 2) +
  geom_point(aes(fill = class),shape = 21,size =4) +
  labs(x = paste0("PC1(",scorex,"%)"),y = paste0("PC2(",scorey,"%)"),col = "",fill = "") +
  #  scale_fill_brewer(palette = "Paired") +
  theme_classic() +
  theme(
    legend.position = "none")


#ggsave("../result/4.aldoa1/ko.mrna.pca.pdf",width = 4,height = 4)
#ggsave("../result/4.aldoa1/ko.mrna.pca.png",width = 4,height = 4)

# count 12
# count.id <- df.q.rna %>% group_by(X1) %>% summarise(n = n()) %>% filter(n > 12)
# 
# to.pca <- df.q.rna %>% mutate(log = log2(fpkm+1)) %>% filter(X1 %in% count.id$X1) %>% 
#   select(X1,sample,log) %>% spread(X1,log)
# 
# df <- to.pca %>% select(-sample) %>% as.data.frame()
# row.names(df) <- to.pca$sample
# 
# df[is.na(df)] <- 0
# pca <- opls(df,crossvalI = nrow(to.pca),predI = 3)
# 
# r2x <- pca@summaryDF[, "R2X(cum)"]
# 
# scorex <- round(pca@modelDF$R2X[1]*100,2)
# scorey <- round(pca@modelDF$R2X[2]*100,2)
# df.score <- data.frame(sample = rownames(pca@scoreMN),
#                        p1 = pca@scoreMN[,"p1"],
#                        p2 = pca@scoreMN[,"p2"]) %>%
#   
#   mutate(class = str_replace(sample,"-\\d$","")) 
# 
# 
# df.mean <- df.score %>% group_by(class) %>% summarise(p1=mean(p1),p2 = mean(p2))
# p.2 <- ggpubr::ggscatter(df.score,x = "p1",y = "p2",fill = "class",ellipse = T,ellipse.type = "convex") +
#   
#   stat_ellipse(aes(p1,p2),geom = "polygon",fill = NA,lty = 2,col = "grey",type = "norm") +
#   geom_text_repel(data = df.mean,aes(p1,p2,label = class)) +  
#   geom_hline(yintercept = 0, colour = "gray",lty = 2) +
#   geom_vline(xintercept = 0, colour = "gray",lty = 2) +
#   geom_point(aes(fill = class),shape = 21,size =4) +
#   labs(x = paste0("PC1(",scorex,"%)"),y = paste0("PC2(",scorey,"%)"),col = "",fill = "") +
#   #  scale_fill_brewer(palette = "Paired") +
#   theme_classic() +
#   theme(
#     legend.position = "none")
# 
# 





count.id <- df.q.rna %>% group_by(X1) %>% summarise(n = n()) %>% filter(n > 6)


df.rna.invivo <- df.q.rna %>% 
  filter(X1 %in% count.id$X1) #%>% 
  #filter(class != "Epi-5.0") %>% 
  #filter(class != "Epi-5.25") %>% 
  #filter(class != "Epi-5.5_invitro") %>% 
  #filter(class != "ExE-5.5_invitro")


unique(df.rna.invivo$class)
unique(df.rna.invivo$cate)








df.q.rna.ko <- read_delim("../../../RNA_ALDOA_KO/report/data/1.identification/gene_fpkm_matrix.xls") %>% 
  gather(sample,fpkm,-ID) %>% left_join(df.id.name) %>% 
  filter(!is.na(genename))


df.inner.1 <- df.rna.invivo %>% filter(X1 %in% df.q.rna.ko$genename) %>% 
  mutate(log = log2(fpkm +1)) %>% 
  select(X1,sample,log) %>% spread(X1,log)

df.inner <- df.q.rna.ko %>% filter(genename %in% df.rna.invivo$X1) %>% 
  group_by(genename,sample) %>% summarise(fpkm = sum(fpkm)) %>% ungroup() %>% 
  mutate(log = log2(fpkm +1)) %>% 
  select(genename,log,sample) %>% spread(genename,log) %>% 
  bind_rows(df.inner.1)



df <- df.inner %>% select(-sample) %>% as.data.frame()
df[is.na(df)] <- 0
row.names(df) <- df.inner$sample

pca <- opls(df,crossvalI = nrow(to.pca),predI = 3)

r2x <- pca@summaryDF[, "R2X(cum)"]

scorex <- round(pca@modelDF$R2X[1]*100,2)
scorey <- round(pca@modelDF$R2X[2]*100,2)
df.score <- data.frame(sample = rownames(pca@scoreMN),
                       p1 = pca@scoreMN[,"p1"],
                       p2 = pca@scoreMN[,"p2"]) %>%
  
  mutate(class = str_replace(sample,"-\\d$","")) %>% 
  mutate(lineage = str_replace(class,"-.+","")) %>% 
  mutate(lineage = if_else(lineage == "E4.5","Batch",
                           if_else(lineage == "TE" | lineage == "ExE","TE-EXE","ICM-EPI")))




df.mean <- df.score %>% group_by(class) %>% summarise(p1=mean(p1),p2 = mean(p2))

ggpubr::ggscatter(df.score,x = "p1",y = "p2",fill = "class",ellipse = T,ellipse.type = "convex") +
  
  stat_ellipse(aes(p1,p2),geom = "polygon",fill = NA,lty = 2,col = "grey",type = "norm") +
  stat_chull(aes(fill = lineage),alpha = 0.1) +
  geom_text_repel(data = df.mean,aes(p1,p2,label = class)) +  
  geom_hline(yintercept = 0, colour = "gray",lty = 2) +
  geom_vline(xintercept = 0, colour = "gray",lty = 2) +
  geom_point(aes(fill = class),shape = 21,size =4) +
  labs(x = paste0("PC1(",scorex,"%)"),y = paste0("PC2(",scorey,"%)"),col = "",fill = "") +
#  scale_fill_brewer(palette = "Paired") +
  theme_classic() +
  theme(
    legend.position = "none")
ggsave("../result/4.aldoa1/ko.mrna.pca.pdf",width = 4,height = 4)
ggsave("../result/4.aldoa1/ko.mrna.pca.png",width = 4,height = 4)

out <- df.inner %>% 
  arrange(sample) %>% 
  mutate(batch = c(rep(1,12),rep(2,40))) %>% 
  relocate(batch,.after = sample)
 
write.table(x = out,"../result/4.aldoa1/ko/two.batch.xls",row.names = F,quote = F,sep = "\t")



#-------------
# difseq
#-------------

# pvalue
# com.1 <- read_delim("../../../RNA_ALDOA_KO/report/data/3.comparison/foldchange2/ICM-KO_ICM-WT/all.xls") %>% 
#   mutate(regulated = if_else(Pvalue < 0.05 & log2FC >1,"up",
#                              if_else(Pvalue < 0.05 & log2FC < -1,"down","none"))) %>% 
#   left_join(df.id.name)
# 
# 
# 
# vol <- com.1 %>%group_by(regulated) %>% summarise(n=n()) %>% ungroup() %>% 
#   mutate(reg = paste0(regulated," (n=",n,")")) %>%
#   left_join(com.1) %>% left_join(df.id.name)
# 
# vol.0  <- vol %>% filter(regulated == "none")
# vol.1 <-  vol %>% filter(regulated != "none")
# 
# df.lab <- vol.1 %>% filter(regulated != "none" )  %>% 
#   filter(!is.na(tf_family) | genename == "Aldoa")
# 
# 
# p1 <- 
#   ggplot(vol.1,aes(log2FC,-log10(Pvalue)))+
#   geom_point(data= vol.0,size = 0.2,col= "grey")+
#   geom_point(aes(col = reg),size = 1) +
#   scale_color_manual(values = c("steelblue","red")) +
#   
#   ggrepel::geom_text_repel(data = df.lab,aes(label = genename),size =3) +
#   labs(col = "",size = "",x = paste0("log2(KO/WT) in ICM"),y = "-log10(pval)") +
#   xlim(-12,12) +
#   ylim(0,15) +
#   theme_classic() +
#   theme(legend.position = "top")
# 
# 
# 
# 
# 
# 
# com.2 <- read_delim("../../../RNA_ALDOA_KO/report/data/3.comparison/foldchange2/TE-KO_TE-WT/all.xls") %>% 
#   mutate(regulated = if_else(Pvalue < 0.05 & log2FC > 1,"up",
#                              if_else(Pvalue < 0.05 & log2FC < -1,"down","none"))) %>% 
#   left_join(df.id.name)
# 
# 
# vol <- com.2 %>%group_by(regulated) %>% summarise(n=n()) %>% ungroup() %>% 
#   mutate(reg = paste0(regulated," (n=",n,")")) %>%
#   left_join(com.2) %>% left_join(df.id.name)
# 
# vol.0  <- vol %>% filter(regulated == "none")
# vol.1 <-  vol %>% filter(regulated != "none")
# 
# df.lab <- vol.1 %>% filter(regulated != "none" )  %>% filter(!is.na(tf_family) | genename == "Aldoa")
# 
# 
# p2 <- 
#   ggplot(vol.1,aes(log2FC,-log10(Pvalue)))+
#   geom_point(data= vol.0,size = 0.2,col= "grey")+
#   geom_point(aes(col = reg),size = 1) +
#   scale_color_manual(values = c("steelblue","red")) +
#   
#   ggrepel::geom_text_repel(data = df.lab,aes(label = genename),size =3) +
#   labs(col = "",size = "",x = paste0("log2(KO/WT) at E4.5-TE"),y = "-log10(pval)") +
#    xlim(-10,10) +
#     ylim(0,18) +
#   theme_classic() +
#   theme(legend.position = "top")
# 
# 
# p1 +p2

#ggsave("../result/4.aldoa1/diff.ko_mrna.vol.pdf",width = 6,height = 3.5)






#-------------
# edgR
#-------------

# pvalue
com.1 <- read_delim("../resource/ko_mrna/diff.edgeR.ICM-KO_ICM-WT.txt") %>% 
  mutate(regulated = if_else(Pvalue < 0.05 & log2FC >1,"KO",
                             if_else(Pvalue < 0.05 & log2FC < -1,"WT","none"))) %>% 
  left_join(df.id.name)



vol <- com.1 %>%group_by(regulated) %>% summarise(n=n()) %>% ungroup() %>% 
  mutate(reg = paste0(regulated," (n=",n,")")) %>%
  left_join(com.1) %>% left_join(df.id.name)

vol.0  <- vol %>% filter(regulated == "none")
vol.1 <-  vol %>% filter(regulated != "none")

df.lab.up <- vol.1 %>% filter(regulated == "KO" )  %>% 
  filter(!is.na(tf_family) | genename == "Aldoa")  %>% 
  filter(tf_family != "-" | is.na(tf_family)) 
df.lab.do <- vol.1 %>% filter(regulated == "WT" )  %>% 
  filter(!is.na(tf_family) | genename == "Aldoa")  %>% 
  filter(tf_family != "-" | is.na(tf_family)) 

#p1 <- 
  ggplot(vol.1,aes(log2FC,-log10(Pvalue)))+
  geom_point(data= vol.0,size = 0.1,col= "grey")+
  geom_point(aes(col = reg),size = 1) +
  scale_color_manual(values = c( "#FB9A99","#A6CEE3")) +

#  ggrepel::geom_text_repel(data = df.lab,aes(label = genename),size =3) +
  labs(col = "",x = expression(log[2]*'(fold change) at E4.5-ICM'),y = expression(log[10]*'('*italic(P)*'val)')) +
 # xlim(-10,10) +
  #  ylim(0,60) +
  theme_classic() +
  theme(legend.position = "none")


ggsave("../result/4.aldoa1/ko_mrna.vol.icm.png",width = 4,height = 4)



ggplot(vol.1,aes(log2FC,-log10(Pvalue)))+
  geom_point(data= vol.0,size = 0.1,col= "grey")+
  geom_point(aes(col = reg),size = 1) +
  scale_color_manual(values = c("#FB9A99","#A6CEE3")) +
  
  ggrepel::geom_text_repel(data = df.lab.up,aes(label = genename),size =3,show.legend = F,col = "#E31A1C") +
  ggrepel::geom_text_repel(data = df.lab.do,aes(label = genename),size =3,show.legend = F,col = "#1F78B4" ) +
  labs(col = "",x = expression(log[2]*'(fold change) at E4.5-ICM'),y = expression(log[10]*'('*italic(P)*'val)')) +
  # xlim(-10,10) +
  #  ylim(0,60) +
  theme_classic() +
  theme(legend.position = c(0.2,0.9))

ggsave("../result/4.aldoa1/ko_mrna.vol.icm.pdf",width = 4,height = 4)





com.2 <- read_delim("../resource/ko_mrna/diff.edgeR.TE-KO_TE-WT.txt") %>% 
  mutate(regulated = if_else(Pvalue < 0.05 & log2FC >1,"KO",
                             if_else(Pvalue < 0.05 & log2FC < -1,"WT","none"))) %>% 
  left_join(df.id.name)


vol <- com.2 %>%group_by(regulated) %>% summarise(n=n()) %>% ungroup() %>% 
  mutate(reg = paste0(regulated," (n=",n,")")) %>%
  left_join(com.2) %>% left_join(df.id.name)

vol.0  <- vol %>% filter(regulated == "none")
vol.1 <-  vol %>% filter(regulated != "none")

df.lab <- vol.1 %>% filter(regulated != "none" )  %>%
  filter(!is.na(tf_family) | genename == "Aldoa")  %>% 
  filter(tf_family != "-" | is.na(tf_family)) 



#p2 <- 
  ggplot(vol.1,aes(log2FC,-log10(Pvalue)))+
  geom_point(data= vol.0,size = 0.2,col= "grey")+
  geom_point(aes(col = reg),size = 1) +
  scale_color_manual(values = c("#E31A1C","#1F78B4")) +
  
  labs(col = "",x = expression(log[2]*'(fold change) at E4.5-TE'),y = expression(log[10]*'('*italic(P)*'val)')) +
    # xlim(-10,10) +
    #  ylim(0,60) +
    theme_classic() +
    theme(legend.position = "none")
  
  
ggsave("../result/4.aldoa1/ko_mrna.vol.te.png",width = 4,height = 4)
  
  
  
  
ggplot(vol.1,aes(log2FC,-log10(Pvalue)))+
    geom_point(data= vol.0,size = 0.1,col= "grey")+
    geom_point(aes(col = reg),size = 1) +
    scale_color_manual(values = c("#E31A1C","#1F78B4")) +
    
    ggrepel::geom_text_repel(data = df.lab,aes(label = genename,colour = reg),size =3,show.legend = F) +
    labs(col = "",x = expression(log[2]*'(fold change) at E4.5-ICM'),y = expression(log[10]*'('*italic(P)*'val)')) +
    # xlim(-10,10) +
    #  ylim(0,60) +
    theme_classic() +
    theme(legend.position = c(0.7,0.9),legend.background = element_blank())
  
ggsave("../result/4.aldoa1/ko_mrna.vol.te.pdf",width = 4,height = 4)
  

  






reg.up.icm <- com.1 %>% filter(regulated == "KO")
reg.do.icm <- com.1 %>% filter(regulated == "WT")
reg.up.te <- com.2 %>% filter(regulated == "KO")
reg.do.te <- com.2 %>% filter(regulated == "WT")


ggVennDiagram::ggVennDiagram(list(ICM_WT = reg.do.icm$ID,
                                  ICM_KO = reg.up.icm$ID,
                                  TE_KO = reg.up.te$ID,
                                  TE_WT = reg.do.te$ID
),label = "count",label_alpha = 0) +
  scale_x_continuous(expand = expansion(mult = c(0.1,0.1)))+
  scale_fill_distiller(palette = "Paired",direction = 1) +
  labs(fill = "Count") +
  theme(legend.position = "bottom")


ggsave("../result/4.aldoa1/ko.venn.pdf",width = 4,height = 4)
ggsave("../result/4.aldoa1/ko.venn.png",width = 4,height = 4)



library(openxlsx)


com.cor <- com.1 %>% 
  mutate(ICM_log2FC = log2FC,ICM_regulated = regulated) %>% 
  select(ID,ICM_log2FC,ICM_regulated) %>% 
  inner_join(com.2) %>% 
  mutate(type = if_else(regulated == "KO" & ICM_regulated == "KO","Both up",
                        if_else(regulated == "WT" & ICM_regulated == "WT","Both down",
                                if_else(regulated == "KO" & ICM_regulated == "WT","Reverse",
                                        if_else(regulated == "WT" & ICM_regulated == "KO","Reverse",
                                                if_else(regulated == "KO" & ICM_regulated == "none","Unique TE",
                                                        if_else(regulated == "WT" & ICM_regulated == "none","Unique TE",
                                                                if_else(regulated == "none" & ICM_regulated == "WT","Unique ICM",
                                                                        if_else(regulated == "none" & ICM_regulated == "KO","Unique ICM","none"
                                                                                
                                                                        )))))))))
#filter(ICM_regulated != "none" & regulated != "none")




to.p.1 <- com.cor %>% filter(type != "none") %>% arrange(type) 
to.p <- com.cor %>% filter(type == "none") %>%
  bind_rows(to.p.1)
to.p$type <- factor(to.p$type,levels = unique(to.p$type),ordered = T)
#to.p <-  com.cor %>% filter(type != "none")
df.lab <- to.p %>% filter(genename == "Aldoa")


to.p <- to.p %>% filter(type != "none")
library(ggpubr)
ggplot(to.p,aes(ICM_log2FC,log2FC)) +
  geom_abline(slope = 1,intercept = 0,lty = 3) +
#  geom_point(aes(col = type,size = type)) +
  geom_point(aes(col = type)) +
  #  geom_point(data = df.lab,shape =21,fill = "tomato",size = 3) +
  geom_smooth(method = "lm") +
  stat_cor() +
  labs(x = expression(log[2]*'(KO/WT) in ICM'),y = expression(log[2]*'(KO/WT) in TE'),col = "") +
  xlim(-10,10) +
  ylim(-10,10) +
  scale_color_brewer(palette = "Set1") +
  
  #scale_size_manual(values = c(01,1,1,1,1,1)) +
  theme_bw() +
  theme(panel.grid = element_blank())



ggsave("../result/4.aldoa1/ko_sig.cor.pdf",width = 4,height = 3)
ggsave("../result/4.aldoa1/ko_sig.cor.png",width = 4,height = 3)




#-----------------------
#
# key gene
# 
#-----------------------

icm.dowm <- c("Aldoa","Pou2f1","Obox6","Zfp936")
icm.up <- c("H1f2","H2ac18","Arid5a","Fos","Fosb","Jun","Klf17","Sox6","Mxd1","Rhox1")

to.heat <- reg.do.icm %>% 
  bind_rows(reg.up.icm) %>% 
  filter(genename %in% c(icm.dowm,icm.up)) %>% 
  left_join(df.tpm) %>% 
  arrange(regulated,genename)


heat <- to.heat %>% select(contains("ICM")) %>% as.matrix()
row.names(heat) <- to.heat$genename


annot.s <- data.frame(Group = c(rep("KO",3),rep("WT",3)))
row.names(annot.s) <- colnames(heat)

col.sample <- RColorBrewer::brewer.pal(4,"Paired")[1:2]
names(col.sample) <- c("KO","WT")
annot.col <- list(Group = col.sample)

heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)
p <- pheatmap::pheatmap(heat,scale= "row",color = heatcol,border_color = "black",legend = F,
                        annotation_col = annot.s,annotation_names_col = F,
                        show_colnames = F,cluster_rows = F,cluster_cols = F,annotation_colors = annot.col)


pp <- ggplotify::as.ggplot(p) +labs(subtitle = "E4.5 ICM")
ggsave(pp,file = "../result/4.aldoa1/ko_icm_gene.pdf",width = 3,height = 4)


te.dowm <- c("Aldoa","Gata4","Fos","Fosb","Sox17","Ascl2","Irx2")
te.up <- c("Nanog","Klf14","Id1","Hr","Fhl2","Otx2","Zscan10")


to.heat <- reg.do.te %>% 
  bind_rows(reg.up.te) %>% 
  filter(genename %in% c(te.dowm,te.up)) %>% 
  left_join(df.tpm) %>% 
  arrange(regulated,genename)


heat <- to.heat %>% select(contains("TE")) %>% select(-regulated) %>%  as.matrix()
row.names(heat) <- to.heat$genename


annot.s <- data.frame(Group = c(rep("KO",3),rep("WT",3)))
row.names(annot.s) <- colnames(heat)

col.sample <- RColorBrewer::brewer.pal(4,"Paired")[3:4]
names(col.sample) <- c("KO","WT")
annot.col <- list(Group = col.sample)

heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)
p <- pheatmap::pheatmap(heat,scale= "row",color = heatcol,border_color = "black",legend = F,
                        annotation_col = annot.s,annotation_names_col = F,
                        show_colnames = F,cluster_rows = F,cluster_cols = F,annotation_colors = annot.col)


pp <- ggplotify::as.ggplot(p) +labs(subtitle = "E4.5 TE")
ggsave(pp,file = "../result/4.aldoa1/ko_te_gene.pdf",width = 3,height = 4)






# icm gene up

icm.dowm <- c("Aldoa","Pou2f1","Obox6","Zfp936")
icm.up <- c("H1f2","H2ac18","Arid5a","Fos","Fosb","Jun","Klf17","Sox6","Mxd1","Rhox1")

to.heat <- reg.do.icm %>% 
  bind_rows(reg.up.icm) %>% 
  filter(genename %in% c(icm.dowm,icm.up)) %>% 
  left_join(df.tpm) %>% 
  arrange(regulated,genename)


heat <- to.heat %>% select(contains("ICM")) %>% as.matrix()
row.names(heat) <- to.heat$genename


annot.s <- data.frame(Group = c(rep("KO",3),rep("WT",3)))
row.names(annot.s) <- colnames(heat)

col.sample <- RColorBrewer::brewer.pal(4,"Paired")[1:2]
names(col.sample) <- c("KO","WT")
annot.col <- list(Group = col.sample)

heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)
p <- pheatmap::pheatmap(heat,scale= "row",color = heatcol,border_color = "black",legend = F,
                        annotation_col = annot.s,annotation_names_col = F,
                   show_colnames = F,cluster_rows = F,cluster_cols = F,annotation_colors = annot.col)


pp <- ggplotify::as.ggplot(p) +labs(subtitle = "E4.5 ICM")
ggsave(pp,file = "../result/4.aldoa1/ko_icm_gene.pdf",width = 3,height = 4)


te.dowm <- c("Aldoa","Gata4","Fos","Fosb","Sox17","Ascl2","Irx2")
te.up <- c("Nanog","Klf14","Id1","Hr","Fhl2","Otx2","Zscan10")


to.heat <- reg.do.te %>% 
  bind_rows(reg.up.te) %>% 
  filter(genename %in% c(te.dowm,te.up)) %>% 
  left_join(df.tpm) %>% 
  arrange(regulated,genename)


heat <- to.heat %>% select(contains("TE")) %>% select(-regulated) %>%  as.matrix()
row.names(heat) <- to.heat$genename


annot.s <- data.frame(Group = c(rep("KO",3),rep("WT",3)))
row.names(annot.s) <- colnames(heat)

col.sample <- RColorBrewer::brewer.pal(4,"Paired")[3:4]
names(col.sample) <- c("KO","WT")
annot.col <- list(Group = col.sample)

heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)
p <- pheatmap::pheatmap(heat,scale= "row",color = heatcol,border_color = "black",legend = F,
                        annotation_col = annot.s,annotation_names_col = F,
                        show_colnames = F,cluster_rows = F,cluster_cols = F,annotation_colors = annot.col)


pp <- ggplotify::as.ggplot(p) +labs(subtitle = "E4.5 TE")
ggsave(pp,file = "../result/4.aldoa1/ko_te_gene.pdf",width = 3,height = 4)







#------------------------
# fun icm
#------------------------


library(tidyverse)
library(org.Mm.eg.db)
library(clusterProfiler)
library(enrichplot)
library(ropls)




geneid <- bitr(df.id.name$ENSEMBL,fromType = "ENSEMBL",toType = c("SYMBOL","ENTREZID"),OrgDb = "org.Mm.eg.db")

# up
to.fun.up <- com.1 %>% 
  filter(regulated == "up")%>% 
  filter(!is.na(genename)) %>% 
  left_join(geneid) %>% 
  group_by(ENTREZID) %>% summarise() %>% ungroup()
  


egup <- enrichGO(gene = to.fun.up$ENTREZID,ont = "bp",OrgDb = "org.Mm.eg.db")
change <- setReadable(egup,OrgDb = org.Mm.eg.db,keyType = "ENTREZID") 
res.icm.go.up <- change@result

# kegg
# ekup <- enrichKEGG( gene = to.fun.up$ENTREZID,
#   organism = "mmu",
#   pvalueCutoff = 1,
#   pAdjustMethod = "BH",
#   minGSSize = 5,
#   maxGSSize = 500,   
#   qvalueCutoff = 1,
#   use_internal_data = FALSE
# )
# 
# change <- setReadable(ekup,OrgDb = org.Mm.eg.db,keyType = "ENTREZID") 
# res.kegg.up <- change@result






# down
to.fun.down <- com.1 %>% 
  filter(regulated == "down")%>% 
  filter(!is.na(genename)) %>%
  left_join(geneid) %>% 
  group_by(ENTREZID) %>% summarise() %>% ungroup()



egdo <- enrichGO(gene = to.fun.down$ENTREZID,ont = "bp",OrgDb = "org.Mm.eg.db")
change <- setReadable(egdo,OrgDb = org.Mm.eg.db,keyType = "ENTREZID") 
res.icm.go.do <- change@result





res.icm.go.ko <- read.xlsx("../result/4.aldoa1/significant.xlsx",sheet = "ICM_ko_up_go")
res.icm.go.wt <- read.xlsx("../result/4.aldoa1/significant.xlsx",sheet = "ICM_ko_down_go")


# plot

s.pathway.1 <- c("positive regulation of fibroblast proliferation",
               "negative regulation of growth",
               "actin filament organization",
               "muscle organ development",
               "regulation of cell-cell adhesion involved in gastrulation")
s.pathway.2 <- c("regulation of insulin receptor signaling pathway",
                 "regulation of extracellular matrix disassembly",
                 "positive regulation of cell cycle",
                 "regulation of myeloid cell differentiation",
                 "pyruvate metabolic process"
                 )


to.p.1 <- res.icm.go.ko %>% filter(Description %in% s.pathway.1) %>% mutate(type = "ICM KO")
to.p.2 <- res.icm.go.wt %>% filter(Description %in% s.pathway.2) %>% mutate(type = "ICM WT")
to.p <- to.p.1 %>% bind_rows(to.p.2) %>% arrange(-pvalue) %>% 
  mutate(Description = str_replace(Description,"regulation","reg.")) %>% 
  mutate(Description = str_replace(Description,"involved","inv."))
to.p$Description <- factor(to.p$Description,levels = to.p$Description,ordered = T)  

#p1 <- 
  ggplot(to.p,aes(-log10(pvalue),Description,fill = type)) +
  geom_col(alpha =  0.7,width = 0.8) +
  geom_text(aes(0.1,Description,label = Description),hjust = 0) +
  facet_grid(type ~., scale= "free_y") +
  theme_bw() +
  scale_fill_manual(values = c("#FB9A99","#A6CEE3")) +
    scale_x_continuous(expand = expansion(mult = c(0,0))) +
    labs(x = expression(-log[10]*'('*italic(P)*"val)")) +
  theme(legend.position = "none",strip.background = element_blank(),
        panel.grid = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank())


ggsave("../result/4.aldoa1/ko_go.icm.pdf",width = 4,height = 4)











#--------------------
# fum te
#--------------------
# up
to.fun.up <- com.2 %>% 
  filter(regulated == "up")%>% 
  filter(!is.na(genename)) %>% 
  left_join(geneid) %>% 
  group_by(ENTREZID) %>% summarise() %>% ungroup()



egup <- enrichGO(gene = to.fun.up$ENTREZID,ont = "bp",OrgDb = "org.Mm.eg.db")
change <- setReadable(egup,OrgDb = org.Mm.eg.db,keyType = "ENTREZID") 
res.te.go.up <- change@result




# down
to.fun.down <- com.2 %>% 
  filter(regulated == "down")%>% 
  filter(!is.na(genename)) %>%
  left_join(geneid) %>% 
  group_by(ENTREZID) %>% summarise() %>% ungroup()



egdo <- enrichGO(gene = to.fun.down$ENTREZID,ont = "bp",OrgDb = "org.Mm.eg.db")
change <- setReadable(egdo,OrgDb = org.Mm.eg.db,keyType = "ENTREZID") 
res.te.go.do <- change@result







res.te.go.ko <- read.xlsx("../result/4.aldoa1/significant.xlsx",sheet = "TE_ko_up_go")
res.te.go.wt <- read.xlsx("../result/4.aldoa1/significant.xlsx",sheet = "TE_ko_down_go")


# plot
s.pathway.1 <- c("actin filament organization",
                 "embryonic pattern specification",
                 "D-glucose transmembrane transport",
                 "positive regulation of cell size",
                 "endoderm development"
                 )
s.pathway.2 <- c("endoderm formation",
                 "embryonic digestive tract morphogenesis",
                 "regulation of canonical Wnt signaling pathway",
                 "gastrulation",
                 "response to oxidative stress"
)


to.p.1 <- res.te.go.ko %>% filter(Description %in% s.pathway.1) %>% mutate(type = "TE KO")
to.p.2 <- res.te.go.wt %>% filter(Description %in% s.pathway.2) %>% mutate(type = "TE WT")
to.p <- to.p.1 %>% bind_rows(to.p.2) %>% arrange(-pvalue) %>% 
  mutate(Description = str_replace(Description,"regulation","reg."))
to.p$Description <- factor(to.p$Description,levels = to.p$Description,ordered = T)  

#p1 <- 
ggplot(to.p,aes(-log10(pvalue),Description,fill = type)) +
  geom_col(alpha =  0.7,width = 0.8) +
  geom_text(aes(0.1,Description,label = Description),hjust = 0) +
  facet_grid(type ~., scale= "free_y") +
  theme_bw() +
  scale_fill_manual(values = c("#E31A1C","#1F78B4")) +
  scale_x_continuous(expand = expansion(mult = c(0,0))) +
  labs(x = expression(-log[10]*'('*italic(P)*"val)")) +
  theme(legend.position = "none",strip.background = element_blank(),
        panel.grid = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank())


ggsave("../result/4.aldoa1/ko_go.te.pdf",width = 4,height = 4)





wb <- createWorkbook()
addWorksheet(wb,"ICM_gene")
writeData(wb,"ICM_gene",com.1)
addWorksheet(wb,"TE_gene")
writeData(wb,"TE_gene",com.2)

addWorksheet(wb,"ICM_ko_up_go")
writeData(wb,"ICM_ko_up_go",res.icm.go.up)
addWorksheet(wb,"ICM_ko_down_go")
writeData(wb,"ICM_ko_down_go",res.icm.go.do)
addWorksheet(wb,"TE_ko_up_go")
writeData(wb,"TE_ko_up_go",res.te.go.up)
addWorksheet(wb,"TE_ko_down_go")
writeData(wb,"TE_ko_down_go",res.te.go.do)

saveWorkbook(wb,file = "../result/4.aldoa1/significant.xlsx",overwrite = T)




#----------
#
# gsea icm
#
#----------

library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(AnnotationDbi)

com.1 <- read_delim("../resource/ko_mrna/diff.edgeR.ICM-KO_ICM-WT.txt") %>% 
  mutate(regulated = if_else(Pvalue < 0.05 & log2FC >1,"KO",
                             if_else(Pvalue < 0.05 & log2FC < -1,"WT","none"))) %>% 
  left_join(df.id.name) %>% 
  group_by(genename) %>% top_n(n = 1,wt = Pvalue) %>% ungroup()


com.2 <- read_delim("../resource/ko_mrna/diff.edgeR.TE-KO_TE-WT.txt") %>% 
  mutate(regulated = if_else(Pvalue < 0.05 & log2FC >1,"KO",
                             if_else(Pvalue < 0.05 & log2FC < -1,"WT","none"))) %>% 
  left_join(df.id.name) %>% 
  group_by(genename) %>% top_n(n = 1,wt = Pvalue)%>% ungroup()





gene_map <- AnnotationDbi::select(org.Mm.eg.db, keys=com.1$genename , keytype="SYMBOL", columns=c("ENTREZID"))
df <- com.1 %>% mutate(SYMBOL = genename) %>% left_join(gene_map,by = "SYMBOL") %>% arrange(-log2FC) %>% filter(!is.na(ENTREZID))

togo <- df$log2FC
names(togo) <- df$ENTREZID

gsegobp <- gseGO(geneList     = togo,
                 OrgDb        = org.Mm.eg.db,
                 ont          = "BP",
                 minGSSize    = 10,
                 maxGSSize    = 2000,
                 pvalueCutoff = 0.5,
                 verbose      = FALSE)



r <- gsegobp@result #%>% filter(pvalue < 0.01)


for(i in 1:nrow(r)){
  i.term <- str_replace(r$Description[i],"\\/","_")
  p <- gseaplot2(gsegobp, i, pvalue_table = T)
  ggsave(p,file = paste0("../result/4.aldoa1/ko_gsea_icm/",i.term,".png"),width =5,height = 5)
}


p <- gseaplot2(gsegobp, 1:10, pvalue_table = TRUE)

ggsave(plot = p,filename = "bp.gse.png",dpi = 400,width = 10,height = 10)





#---------------
#
# heatmap of kegg
#
#
#
#----------------



com.1 <- read_delim("../resource/ko_mrna/diff.edgeR.ICM-KO_ICM-WT.txt") %>% 
  mutate(regulated = if_else(Pvalue < 0.05 & log2FC >1,"KO",
                             if_else(Pvalue < 0.05 & log2FC < -1,"WT","none"))) %>% 
  left_join(df.id.name) 



com.2 <- read_delim("../resource/ko_mrna/diff.edgeR.TE-KO_TE-WT.txt") %>% 
  mutate(regulated = if_else(Pvalue < 0.05 & log2FC >1,"KO",
                             if_else(Pvalue < 0.05 & log2FC < -1,"WT","none"))) %>% 
  left_join(df.id.name) 



reg.up.icm <- com.1 %>% filter(regulated == "KO")
reg.do.icm <- com.1 %>% filter(regulated == "WT")
reg.up.te <- com.2 %>% filter(regulated == "KO")
reg.do.te <- com.2 %>% filter(regulated == "WT")



df.tf <- read_delim("../result/0.processing/final.tf.txt")



df.go.up <- read.xlsx("../result/4.aldoa1/significant.xlsx",sheet = "ICM_ko_up_go") 
df.go.do <- read.xlsx("../result/4.aldoa1/significant.xlsx",sheet = "ICM_ko_down_go") 


sel.marker <- reg.up.icm %>% filter(genename %in% df.tf$Gene) %>% mutate(geneID = genename) %>% select(geneID) %>% arrange(geneID)

sel.1 <- df.go.up %>% filter(Description == "actin filament organization") %>% 
  separate_rows(geneID,sep = "/") %>% anti_join(sel.marker) %>% select(geneID) %>% arrange(geneID)

sel.2 <- df.go.up %>% filter(Description == "negative regulation of growth") %>% 
  separate_rows(geneID,sep = "/") %>% anti_join(sel.marker) %>% anti_join(sel.1,by = "geneID") %>% select(geneID) %>% arrange(geneID)

sel.marker.wt <- reg.do.icm %>% filter(genename %in% df.tf$Gene) %>% mutate(geneID = genename) %>% select(geneID) %>% arrange(geneID)

sel.3 <- df.go.do %>% filter(Description == "positive regulation of cell cycle") %>% 
  separate_rows(geneID,sep = "/") %>% anti_join(sel.marker) %>% select(geneID) %>% 
  anti_join(sel.marker.wt)  %>% select(geneID) %>% arrange(geneID)

sel.4 <- df.go.do %>% filter(Description == "pyruvate metabolic process") %>% 
  separate_rows(geneID,sep = "/")  %>% anti_join(sel.3,by = "geneID") %>% select(geneID) %>% arrange(geneID)


to.heat <- 
  sel.marker %>% bind_rows(sel.1) %>% bind_rows(sel.2) %>% 
  left_join(reg.up.icm ,by = c("geneID" = "genename"))%>% 
  left_join(df.tpm,by = "ID") 


to.heat.1 <- 
  sel.marker.wt %>% bind_rows(sel.3) %>% bind_rows(sel.4) %>% 
  left_join(reg.do.icm ,by = c("geneID" = "genename"))%>% 
  left_join(df.tpm,by = "ID") 


heat <- to.heat %>% bind_rows(to.heat.1) %>% dplyr::select(contains("ICM"),-regulated) %>% t()
colnames(heat) <- c(to.heat$geneID,to.heat.1$geneID)





annot.s <- data.frame(Group = c(rep("KO",3),rep("WT",3)))
row.names(annot.s) <- rownames(heat)

col.sample <- c("#FB9A99","#A6CEE3")
names(col.sample) <- c("KO","WT")
annot.col <- list(Group = col.sample)

heatcol <- colorRampPalette(c("green4","white","orange"))(100)
p <- pheatmap::pheatmap(heat,scale= "column",color = heatcol,border_color = "black",#legend = F,
                        annotation_row = annot.s,annotation_names_col = F,annotation_names_row = F,angle_col = 90,
                        show_colnames = T,show_rownames = F,cluster_rows = F,cluster_cols = F,annotation_colors = annot.col)

pp <- ggplotify::as.ggplot(p)

ggsave(pp,file = "../result/4.aldoa1/ko_gene.icm.pdf",width = 10,height = 2)














df.go.up <- read.xlsx("../result/4.aldoa1/significant.xlsx",sheet = "TE_ko_up_go") 
df.go.do <- read.xlsx("../result/4.aldoa1/significant.xlsx",sheet = "TE_ko_down_go") 


sel.marker <- reg.up.te %>% filter(genename %in% df.tf$Gene) %>% mutate(geneID = genename) %>% select(geneID) %>% arrange(geneID)

sel.1 <- df.go.up %>% filter(Description == "actin filament organization") %>% 
  separate_rows(geneID,sep = "/") %>% anti_join(sel.marker) %>% select(geneID) %>% arrange(geneID)

sel.2 <- df.go.up %>% filter(Description == "D-glucose transmembrane transport") %>% 
  separate_rows(geneID,sep = "/") %>% anti_join(sel.marker) %>% anti_join(sel.1,by = "geneID") %>% select(geneID) %>% arrange(geneID)

sel.marker.wt <- reg.do.te %>% filter(genename %in% df.tf$Gene) %>% mutate(geneID = genename) %>% select(geneID) %>% arrange(geneID)

sel.3 <- df.go.do %>% filter(Description == "gastrulation") %>% 
  separate_rows(geneID,sep = "/") %>% anti_join(sel.marker) %>% select(geneID) %>% 
  anti_join(sel.marker.wt)  %>% select(geneID) %>% arrange(geneID)

sel.4 <- df.go.do %>% filter(Description == "response to oxidative stress") %>% 
  separate_rows(geneID,sep = "/")  %>% anti_join(sel.3,by = "geneID") %>% select(geneID) %>% arrange(geneID)


to.heat <- 
  sel.marker %>% bind_rows(sel.1) %>% bind_rows(sel.2) %>% 
  left_join(reg.up.te ,by = c("geneID" = "genename"))%>% 
  left_join(df.tpm,by = "ID") 


to.heat.1 <- 
  sel.marker.wt %>% bind_rows(sel.3) %>% bind_rows(sel.4) %>% 
  left_join(reg.do.te ,by = c("geneID" = "genename"))%>% 
  left_join(df.tpm,by = "ID") 


heat <- to.heat %>% bind_rows(to.heat.1) %>% dplyr::select(contains("TE"),-regulated) %>% t()
colnames(heat) <- c(to.heat$geneID,to.heat.1$geneID)





annot.s <- data.frame(Group = c(rep("KO",3),rep("WT",3)))
row.names(annot.s) <- rownames(heat)

col.sample <- c("#E31A1C","#1F78B4")
names(col.sample) <- c("KO","WT")
annot.col <- list(Group = col.sample)

heatcol <- colorRampPalette(c("green4","white","orange"))(100)
p <- pheatmap::pheatmap(heat,scale= "column",color = heatcol,border_color = "black",#legend = F,
                        annotation_row = annot.s,annotation_names_col = F,annotation_names_row = F,angle_col = 90,
                        show_colnames = T,show_rownames = F,cluster_rows = F,cluster_cols = F,annotation_colors = annot.col)

pp <- ggplotify::as.ggplot(p)

ggsave(pp,file = "../result/4.aldoa1/ko_gene.te.pdf",width = 10,height = 2)








