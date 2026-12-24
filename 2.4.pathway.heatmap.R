library(tidyverse)
library(openxlsx)
library(RColorBrewer)
library(ggpubr)
library(ropls)
library(ggrepel)
library(ggVennDiagram)
library(ComplexHeatmap)


# sample information
load("../resource/mouse.uniprot.function.rda")
df.name <- fun$protein %>% select(protein,genename)


sample <- read.xlsx("../resource/sample.xlsx")
file.peri <- read.xlsx("../result/intensity.xlsx",sheet = "zscore")
file.cell  <- read.xlsx("../resource/publish//mmc1.xlsx",sheet = "Mouse_log2_normalized_withQC")# %>% 
file.ncb  <- read.xlsx("../resource/publish/41556_2026_1937_MOESM3_ESM.xlsx",sheet = "Mouse")# %>% 


df.kegg <- read.xlsx("../result/2.cluster/cluster.xlsx") %>% 
  mutate(term = kegg_pathway) %>% 
  filter(!is.na(term) ) %>% 
  separate_rows(term,sep =";") %>% 
  separate(term,into = c("l1","l2","l3"),sep = "\\|\\|") %>% separate(l3,into = c("termid","term"),sep = "\\:\\:") %>% 
  select(Cluster,ID,genename,termid,term)



#-----------------------------------------
#
# autophagy
#
#-----------------------------------------


df.target <- df.kegg %>% filter(termid == "04140"  ) %>% 
  filter(Cluster == "01" | Cluster == "02"  ) %>%
  mutate(Gene = genename) %>% 
  group_by(ID,Gene,Cluster) %>% summarise() %>% ungroup() %>% arrange(Gene)





#------
# heatmap 1: pre-implantation
#------



df.q.class <- file.peri %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample) %>% 
  group_by(ID,Gene,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean)


df.heat.0 <- df.q.class %>% mutate(Morula_1 =  Morula) %>% 
  select(Morula_1,E3p5_TE,E4p5_TE,E5p0_TE,E5p5_EXE,E6p5_EXE)

to.heat <- df.q.class %>% 
  select(ID,Gene,Morula,E3p5_ICM,E4p5_ICM,E5p0_ICM,E5p5_EPI,E6p5_EPI) %>% 
  bind_cols(df.heat.0)




tar.heat <- df.target %>% 
  arrange(Gene) %>% 
  select(ID,Gene,Cluster,) %>% left_join(to.heat,by = c("ID","Gene")) 

heat <- tar.heat %>% select(-ID,-Gene,-Cluster) %>% as.matrix()
rownames(heat ) <- tar.heat$Gene



annot.sample <- data.frame(Time = rep(c(2.5,3.5,4.5,5.0,5.5,6.5),2),
                           Lineage = c(rep("ICM-EPI",6),rep("TE-EXE",6))       )
rownames(annot.sample) <- colnames(heat)


a.t <- annot.sample %>% select(Time) %>%  as.matrix()
a.c <- annot.sample %>% select(Lineage) %>%  as.matrix()


col.time <- brewer.pal(6,"YlOrRd")
names(col.time) <- sort(unique(annot.sample$Time),decreasing = F)



col.cate <- c(brewer.pal(3, "Set2"))[2:3]
names(col.cate) <- c("ICM-EPI","TE-EXE")

annotcol <- list(Lineage = col.cate,Time = col.time)

ha1 = HeatmapAnnotation(Time = a.t, 
                        Lineage = a.c,col =  annotcol,
                        show_annotation_name =F,
#                        annotation_legend_param = list(Time = list(ncol = 2),
#                                                       Lineage = list(ncol = 1)),
                        show_legend = F
                        )






heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)

p<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                         #  heatmap_legend_param=list(title="z-score",direction = "horizontal"),
                           show_heatmap_legend = FALSE,
                           # column setting
                           top_annotation = ha1,
                           column_split = annot.sample$Lineage,column_title = NULL,
                           show_column_names = F,
                           
                           cluster_columns = F,
                           column_title_gp=grid::gpar(fontsize=10),
                           ## row setting
                           cluster_rows =F,
                           #                           right_annotation = ha2,
                           row_title = NULL,
                           show_row_names = T,
                           border = T
                           
                           
                           
)





#------
# heatmap 2: liuzhen
#------

to.scale <- file.cell %>% 
  gather(sample,int,-Gene_Name) %>% 
  spread(Gene_Name,int) 

df.scale <- to.scale %>% select(-sample) %>% scale() %>% bind_cols(sample = to.scale$sample) %>% 
  gather(Gene,int,-sample) %>% 
  mutate(class = str_replace(sample,"_Rep\\d+","")) %>% 
  group_by(class,Gene) %>% summarise(mean =mean(int)) %>% 
  spread(class,mean)


target.heat <- df.scale %>% 
  filter(Gene %in% df.target$Gene) %>% 
  select(Gene,MII,L1C,L2C,`4C`,`8C`,`Mor`,Blast)


heat <- target.heat %>% select(-Gene)  %>% as.matrix()
rownames(heat) <- target.heat$Gene


p0<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                            show_heatmap_legend = FALSE,
                            
                            # column setting
                            #  top_annotation = ha1,
                            # column_split = annot.sample$category,column_title = NULL,
                            show_column_names = T,
                            column_names_side = "top",
                            
                            cluster_columns = F,
                            column_title_gp=grid::gpar(fontsize=10),
                            ## row setting
                            cluster_rows =F,
                            #                           right_annotation = ha2,
                            row_title = NULL,
                            show_row_names = F,
                            border = T
                            
                            
)






#------
# heatmap 3: ncb
#------

to.scale <- file.ncb %>% select(Gene.Symbol,5:ncol(file.ncb)) %>% 
  gather(sample,int,-Gene.Symbol) %>% 
  spread(Gene.Symbol,int) 


df.scale <- to.scale %>% select(-sample) %>% scale() %>% bind_cols(sample = to.scale$sample) %>% 
  gather(Gene,int,-sample) %>% 
  mutate(class = str_replace(sample,"_p_rep\\d+","")) %>% 
  group_by(class,Gene) %>% summarise(mean =mean(int)) %>% 
  spread(class,mean)



target.heat <- df.scale %>% 
  filter(Gene %in% df.target$Gene) %>% 
  select(Gene,mNaive,mPrimed,mEarly,mLate) 

heat <- target.heat %>% select(-Gene)  %>% as.matrix()
rownames(heat) <- target.heat$Gene


p1<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                            show_heatmap_legend = FALSE,
                            
                            # column setting
                            #  top_annotation = ha1,
                            # column_split = annot.sample$category,column_title = NULL,
                            show_column_names = T,
                            column_names_side = "top",
                            
                            cluster_columns = F,
                            column_title_gp=grid::gpar(fontsize=10),
                            ## row setting
                            cluster_rows =F,
                            #                           right_annotation = ha2,
                            row_title = NULL,
                            show_row_names = T,
                            border = T
                            
                            
)




#------
# heatmap combine
#------
p
#p1
#p0

ht_list <- p 

pdf("../result/2.cluster/kegg/autophagy.pdf",width = 4,height = 9)
draw(ht_list,
     merge_legend = T,
     heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 3, 2, 5), "mm"))

dev.off()






#-----------------------------------------
#
# TCA cycle
#
#-----------------------------------------


df.target <- df.kegg %>% filter(termid == "00020"  ) %>% 
  filter(Cluster == "01" |
          Cluster == "02"  ) %>%
 # filter(genename != "Ogdhl") %>% 
  mutate(Gene = genename) %>% 
  group_by(ID,Gene,Cluster) %>% summarise() %>% ungroup() %>% arrange(Gene)
 




#------
# heatmap 1: pre-implantation
#------



df.q.class <- file.peri %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample) %>% 
  group_by(ID,Gene,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean)


df.heat.0 <- df.q.class %>% mutate(Morula_1 =  Morula) %>% 
  select(Morula_1,E3p5_TE,E4p5_TE,E5p0_TE,E5p5_EXE,E6p5_EXE)

to.heat <- df.q.class %>% 
  select(ID,Gene,Morula,E3p5_ICM,E4p5_ICM,E5p0_ICM,E5p5_EPI,E6p5_EPI) %>% 
  bind_cols(df.heat.0)




tar.heat <- df.target %>% 
  arrange(Gene) %>% 
  select(ID,Gene,Cluster,) %>% left_join(to.heat,by = c("ID","Gene")) 

heat <- tar.heat %>% select(-ID,-Gene,-Cluster) %>% as.matrix()
rownames(heat ) <- tar.heat$Gene



annot.sample <- data.frame(Time = rep(c(2.5,3.5,4.5,5.0,5.5,6.5),2),
                           Lineage = c(rep("ICM-EPI",6),rep("TE-EXE",6))       )
rownames(annot.sample) <- colnames(heat)


a.t <- annot.sample %>% select(Time) %>%  as.matrix()
a.c <- annot.sample %>% select(Lineage) %>%  as.matrix()


col.time <- brewer.pal(6,"YlOrRd")
names(col.time) <- sort(unique(annot.sample$Time),decreasing = F)



col.cate <- c(brewer.pal(3, "Set2"))[2:3]
names(col.cate) <- c("ICM-EPI","TE-EXE")

annotcol <- list(Lineage = col.cate,Time = col.time)

ha1 = HeatmapAnnotation(Time = a.t, 
                        Lineage = a.c,col =  annotcol,
                        show_annotation_name =F,
                        annotation_legend_param = list(Time = list(ncol = 2),
                                                       Lineage = list(ncol = 1)),
                        show_legend = F
                        )






heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)

p<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                            # heatmap_legend_param=list(title="z-score",direction = "horizontal"),
                             show_heatmap_legend = F,
                             # column setting
                             top_annotation = ha1,
                            column_split = annot.sample$Lineage,column_title = NULL,
                             show_column_names = F,
                        
                             cluster_columns = F,
                             column_title_gp=grid::gpar(fontsize=10),
                             ## row setting
                             cluster_rows =F,
  #                           right_annotation = ha2,
                             row_title = NULL,
                             show_row_names = T,
                             border = T
                             
 
                                                       
)





#------
# heatmap 2: liuzhen
#------

to.scale <- file.cell %>% 
  gather(sample,int,-Gene_Name) %>% 
  spread(Gene_Name,int) 

df.scale <- to.scale %>% select(-sample) %>% scale() %>% bind_cols(sample = to.scale$sample) %>% 
  gather(Gene,int,-sample) %>% 
  mutate(class = str_replace(sample,"_Rep\\d+","")) %>% 
  group_by(class,Gene) %>% summarise(mean =mean(int)) %>% 
  spread(class,mean)


target.heat <- df.scale %>% 
  filter(Gene %in% df.target$Gene) %>% 
  select(Gene,MII,L1C,L2C,`4C`,`8C`,`Mor`,Blast)
  
  
heat <- target.heat %>% select(-Gene)  %>% as.matrix()
rownames(heat) <- target.heat$Gene


p0<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                            show_heatmap_legend = FALSE,
                           
                           # column setting
                         #  top_annotation = ha1,
                          # column_split = annot.sample$category,column_title = NULL,
                           show_column_names = T,
                         column_names_side = "top",
                           
                           cluster_columns = F,
                           column_title_gp=grid::gpar(fontsize=10),
                           ## row setting
                           cluster_rows =F,
                           #                           right_annotation = ha2,
                           row_title = NULL,
                           show_row_names = F,
                           border = T
                           
                           
)






#------
# heatmap 3: ncb
#------

to.scale <- file.ncb %>% select(Gene.Symbol,5:ncol(file.ncb)) %>% 
  gather(sample,int,-Gene.Symbol) %>% 
  spread(Gene.Symbol,int) 


df.scale <- to.scale %>% select(-sample) %>% scale() %>% bind_cols(sample = to.scale$sample) %>% 
  gather(Gene,int,-sample) %>% 
  mutate(class = str_replace(sample,"_p_rep\\d+","")) %>% 
  group_by(class,Gene) %>% summarise(mean =mean(int)) %>% 
  spread(class,mean)



target.heat <- df.scale %>% 
  filter(Gene %in% df.target$Gene) %>% 
  select(Gene,mNaive,mPrimed,mEarly,mLate) 
  
heat <- target.heat %>% select(-Gene)  %>% as.matrix()
rownames(heat) <- target.heat$Gene


p1<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                            show_heatmap_legend = FALSE,
                            
                            # column setting
                            #  top_annotation = ha1,
                            # column_split = annot.sample$category,column_title = NULL,
                            show_column_names = T,
                            column_names_side = "top",
                            
                            cluster_columns = F,
                            column_title_gp=grid::gpar(fontsize=10),
                            ## row setting
                            cluster_rows =F,
                            #                           right_annotation = ha2,
                            row_title = NULL,
                            show_row_names = T,
                            border = T
                            
                            
)




#------
# heatmap combine
#------
ht_list <- p

pdf("../result/2.cluster/kegg/tca.pdf",width = 4,height = 4)
draw(ht_list,
     merge_legend = T,
     heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 3, 2, 5), "mm"))


dev.off()









#-----------------------------------------
#
# mTOR
#
#-----------------------------------------


df.target <- df.kegg %>% filter(termid == "04150"  ) %>% 
  filter(Cluster == "03"  ) %>%
  mutate(Gene = genename) %>% 
  group_by(ID,Gene,Cluster) %>% summarise() %>% ungroup() %>% arrange(Gene)





sample <- read.xlsx("../resource/sample.xlsx")

df.q.class <- file.peri %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample) %>% 
  group_by(ID,Gene,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean)


df.heat.0 <- df.q.class %>% mutate(Morula_1 =  Morula) %>% 
  select(Morula_1,E3p5_TE,E4p5_TE,E5p0_TE,E5p5_EXE,E6p5_EXE)

to.heat <- df.q.class %>% 
  select(ID,Gene,Morula,E3p5_ICM,E4p5_ICM,E5p0_ICM,E5p5_EPI,E6p5_EPI) %>% 
  bind_cols(df.heat.0)




tar.heat <- df.target %>% 
  arrange(Gene) %>% 
  select(ID,Gene,Cluster,) %>% left_join(to.heat,by = c("ID","Gene")) 

heat <- tar.heat %>% select(-ID,-Gene,-Cluster) %>% as.matrix()
rownames(heat ) <- tar.heat$Gene



annot.sample <- data.frame(Time = rep(c(2.5,3.5,4.5,5.0,5.5,6.5),2),
                           Lineage = c(rep("ICM-EPI",6),rep("TE-EXE",6))       )
rownames(annot.sample) <- colnames(heat)


a.t <- annot.sample %>% select(Time) %>%  as.matrix()
a.c <- annot.sample %>% select(Lineage) %>%  as.matrix()


col.time <- brewer.pal(6,"YlOrRd")
names(col.time) <- sort(unique(annot.sample$Time),decreasing = F)



col.cate <- c(brewer.pal(3, "Set2"))[2:3]
names(col.cate) <- c("ICM-EPI","TE-EXE")

annotcol <- list(Lineage = col.cate,Time = col.time)

ha1 = HeatmapAnnotation(Time = a.t, 
                        Lineage = a.c,col =  annotcol,
                        show_annotation_name =F,
                        annotation_legend_param = list(Time = list(ncol = 2),
                                                       Lineage = list(ncol = 1)),
                        show_legend = F)






heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)

p<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                          # heatmap_legend_param=list(title="z-score",direction = "horizontal"),
                           show_heatmap_legend = F,
                           # column setting
                           top_annotation = ha1,
                           column_split = annot.sample$Lineage,column_title = NULL,
                           show_column_names = F,
                           
                           cluster_columns = F,
                           column_title_gp=grid::gpar(fontsize=10),
                           ## row setting
                           cluster_rows =F,
                           #                           right_annotation = ha2,
                           row_title = NULL,
                           show_row_names = T,
                           border = T
                           
                           
                           
)


ht_list <- p 

pdf("../result/2.cluster/kegg/mTOR.pdf",width = 4,height = 4)
draw(ht_list,
     merge_legend = T,
     heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 3, 2, 5), "mm"))

dev.off()










#-----------------------------------------
#
# fatty acid degradation
#
#-----------------------------------------


df.target <- df.kegg %>% filter(termid == "00071"  ) %>% 
  filter(Cluster == "04"  ) %>%
  mutate(Gene = genename) %>% 
  group_by(ID,Gene,Cluster) %>% summarise() %>% ungroup() %>% arrange(Gene)





df.q.class <- file.peri %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample) %>% 
  group_by(ID,Gene,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean)


df.heat.0 <- df.q.class %>% mutate(Morula_1 =  Morula) %>% 
  select(Morula_1,E3p5_TE,E4p5_TE,E5p0_TE,E5p5_EXE,E6p5_EXE)

to.heat <- df.q.class %>% 
  select(ID,Gene,Morula,E3p5_ICM,E4p5_ICM,E5p0_ICM,E5p5_EPI,E6p5_EPI) %>% 
  bind_cols(df.heat.0)




tar.heat <- df.target %>% 
  arrange(Gene) %>% 
  select(ID,Gene,Cluster,) %>% left_join(to.heat,by = c("ID","Gene")) 

heat <- tar.heat %>% select(-ID,-Gene,-Cluster) %>% as.matrix()
rownames(heat ) <- tar.heat$Gene



annot.sample <- data.frame(Time = rep(c(2.5,3.5,4.5,5.0,5.5,6.5),2),
                           Lineage = c(rep("ICM-EPI",6),rep("TE-EXE",6))       )
rownames(annot.sample) <- colnames(heat)


a.t <- annot.sample %>% select(Time) %>%  as.matrix()
a.c <- annot.sample %>% select(Lineage) %>%  as.matrix()


col.time <- brewer.pal(6,"YlOrRd")
names(col.time) <- sort(unique(annot.sample$Time),decreasing = F)



col.cate <- c(brewer.pal(3, "Set2"))[2:3]
names(col.cate) <- c("ICM-EPI","TE-EXE")

annotcol <- list(Lineage = col.cate,Time = col.time)

ha1 = HeatmapAnnotation(Time = a.t, 
                        Lineage = a.c,col =  annotcol,
                        show_annotation_name =F,
 #                       annotation_legend_param = list(Time = list(ncol = 2),
#                                                       Lineage = list(ncol = 1)),
                        show_legend = F)






heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)

p<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                           show_heatmap_legend = F,
                           
                           # column setting
                           top_annotation = ha1,
                           column_split = annot.sample$Lineage,column_title = NULL,
                           show_column_names = F,
                           
                           cluster_columns = F,
                           column_title_gp=grid::gpar(fontsize=10),
                           ## row setting
                           cluster_rows =F,
                           #                           right_annotation = ha2,
                           row_title = NULL,
                           show_row_names = T,
                           border = T
                           
                           
                           
)




ht_list <- p 

pdf("../result/2.cluster/kegg/fa-degradation.pdf",width = 4,height = 3)
draw(ht_list,
     merge_legend = T,
     heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 3, 2, 5), "mm"))

dev.off()






#-----------------------------------------
#
# fatty acid degradation
#
#-----------------------------------------



df.target <- df.kegg %>% filter(termid == "00100"  ) %>% 
  filter(Cluster == "04"  ) %>%
  mutate(Gene = genename) %>% 
  group_by(ID,Gene,Cluster) %>% summarise() %>% ungroup() %>% arrange(Gene)







df.q.class <- file.peri %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample) %>% 
  group_by(ID,Gene,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean)


df.heat.0 <- df.q.class %>% mutate(Morula_1 =  Morula) %>% 
  select(Morula_1,E3p5_TE,E4p5_TE,E5p0_TE,E5p5_EXE,E6p5_EXE)

to.heat <- df.q.class %>% 
  select(ID,Gene,Morula,E3p5_ICM,E4p5_ICM,E5p0_ICM,E5p5_EPI,E6p5_EPI) %>% 
  bind_cols(df.heat.0)




tar.heat <- df.target %>% 
  arrange(Gene) %>% 
  select(ID,Gene,Cluster,) %>% left_join(to.heat,by = c("ID","Gene")) 

heat <- tar.heat %>% select(-ID,-Gene,-Cluster) %>% as.matrix()
rownames(heat ) <- tar.heat$Gene



annot.sample <- data.frame(Time = rep(c(2.5,3.5,4.5,5.0,5.5,6.5),2),
                           Lineage = c(rep("ICM-EPI",6),rep("TE-EXE",6))       )
rownames(annot.sample) <- colnames(heat)


a.t <- annot.sample %>% select(Time) %>%  as.matrix()
a.c <- annot.sample %>% select(Lineage) %>%  as.matrix()


col.time <- brewer.pal(6,"YlOrRd")
names(col.time) <- sort(unique(annot.sample$Time),decreasing = F)



col.cate <- c(brewer.pal(3, "Set2"))[2:3]
names(col.cate) <- c("ICM-EPI","TE-EXE")

annotcol <- list(Lineage = col.cate,Time = col.time)

ha1 = HeatmapAnnotation(Time = a.t, 
                        Lineage = a.c,col =  annotcol,
                        show_annotation_name =F,
                        #                       annotation_legend_param = list(Time = list(ncol = 2),
                        #                                                       Lineage = list(ncol = 1)),
                        show_legend = F)






heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)

p<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                           show_heatmap_legend = F,
                           
                           # column setting
                           top_annotation = ha1,
                           column_split = annot.sample$Lineage,column_title = NULL,
                           show_column_names = F,
                           
                           cluster_columns = F,
                           column_title_gp=grid::gpar(fontsize=10),
                           ## row setting
                           cluster_rows =F,
                           #                           right_annotation = ha2,
                           row_title = NULL,
                           show_row_names = T,
                           border = T
                           
                           
                           
)




ht_list <- p 

pdf("../result/2.cluster/kegg/Steroid-biosynthesis.pdf",width = 4,height = 2)
draw(ht_list,
     merge_legend = T,
     heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 3, 2, 5), "mm"))

dev.off()




#-----
# oxi
#-----




df.target <- df.kegg %>% filter(termid == "00190"  ) %>% 
  filter(Cluster == "08"  ) %>%
  mutate(Gene = genename) %>% 
  group_by(ID,Gene,Cluster) %>% summarise() %>% ungroup() %>% arrange(Gene)







df.q.class <- file.peri %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample) %>% 
  group_by(ID,Gene,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean)


df.heat.0 <- df.q.class %>% mutate(Morula_1 =  Morula) %>% 
  select(Morula_1,E3p5_TE,E4p5_TE,E5p0_TE,E5p5_EXE,E6p5_EXE)

to.heat <- df.q.class %>% 
  select(ID,Gene,Morula,E3p5_ICM,E4p5_ICM,E5p0_ICM,E5p5_EPI,E6p5_EPI) %>% 
  bind_cols(df.heat.0)




tar.heat <- df.target %>% 
  arrange(Gene) %>% 
  select(ID,Gene,Cluster,) %>% left_join(to.heat,by = c("ID","Gene")) 

heat <- tar.heat %>% select(-ID,-Gene,-Cluster) %>% as.matrix()
rownames(heat ) <- tar.heat$Gene



annot.sample <- data.frame(Time = rep(c(2.5,3.5,4.5,5.0,5.5,6.5),2),
                           Lineage = c(rep("ICM-EPI",6),rep("TE-EXE",6))       )
rownames(annot.sample) <- colnames(heat)


a.t <- annot.sample %>% select(Time) %>%  as.matrix()
a.c <- annot.sample %>% select(Lineage) %>%  as.matrix()


col.time <- brewer.pal(6,"YlOrRd")
names(col.time) <- sort(unique(annot.sample$Time),decreasing = F)



col.cate <- c(brewer.pal(3, "Set2"))[2:3]
names(col.cate) <- c("ICM-EPI","TE-EXE")

annotcol <- list(Lineage = col.cate,Time = col.time)

ha1 = HeatmapAnnotation(Time = a.t, 
                        Lineage = a.c,col =  annotcol,
                        show_annotation_name =F,
                        #                       annotation_legend_param = list(Time = list(ncol = 2),
                        #                                                       Lineage = list(ncol = 1)),
                        show_legend = F)






heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)

p<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                           show_heatmap_legend = F,
                           
                           # column setting
                           top_annotation = ha1,
                           column_split = annot.sample$Lineage,column_title = NULL,
                           show_column_names = F,
                           
                           cluster_columns = F,
                           column_title_gp=grid::gpar(fontsize=10),
                           ## row setting
                           cluster_rows =F,
                           #                           right_annotation = ha2,
                           row_title = NULL,
                           show_row_names = T,
                           border = T
                           
                           
                           
)




ht_list <- p 

pdf("../result/2.cluster/kegg/oxidated-phosphorylation.pdf",width = 4,height = 10)
draw(ht_list,
     merge_legend = T,
     heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 3, 2, 5), "mm"))

dev.off()





#-----
# hif
#-----




df.target <- df.kegg %>% filter(termid == "04066"  ) %>% 
  filter(Cluster == "03"  ) %>%
  mutate(Gene = genename) %>% 
  group_by(ID,Gene,Cluster) %>% summarise() %>% ungroup() %>% arrange(Gene) %>% 
  group_by(Gene) %>% top_n(n=1,wt = ID) %>% ungroup()







df.q.class <- file.peri %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample) %>% 
  group_by(ID,Gene,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean)


df.heat.0 <- df.q.class %>% mutate(Morula_1 =  Morula) %>% 
  select(Morula_1,E3p5_TE,E4p5_TE,E5p0_TE,E5p5_EXE,E6p5_EXE)

to.heat <- df.q.class %>% 
  select(ID,Gene,Morula,E3p5_ICM,E4p5_ICM,E5p0_ICM,E5p5_EPI,E6p5_EPI) %>% 
  bind_cols(df.heat.0)




tar.heat <- df.target %>% 
  arrange(Gene) %>% 
  select(ID,Gene,Cluster,) %>% left_join(to.heat,by = c("ID","Gene")) 

heat <- tar.heat %>% select(-ID,-Gene,-Cluster) %>% as.matrix()
rownames(heat ) <- tar.heat$Gene



annot.sample <- data.frame(Time = rep(c(2.5,3.5,4.5,5.0,5.5,6.5),2),
                           Lineage = c(rep("ICM-EPI",6),rep("TE-EXE",6))       )
rownames(annot.sample) <- colnames(heat)


a.t <- annot.sample %>% select(Time) %>%  as.matrix()
a.c <- annot.sample %>% select(Lineage) %>%  as.matrix()


col.time <- brewer.pal(6,"YlOrRd")
names(col.time) <- sort(unique(annot.sample$Time),decreasing = F)



col.cate <- c(brewer.pal(3, "Set2"))[2:3]
names(col.cate) <- c("ICM-EPI","TE-EXE")

annotcol <- list(Lineage = col.cate,Time = col.time)

ha1 = HeatmapAnnotation(Time = a.t, 
                        Lineage = a.c,col =  annotcol,
                        show_annotation_name =F,
                        #                       annotation_legend_param = list(Time = list(ncol = 2),
                        #                                                       Lineage = list(ncol = 1)),
                        show_legend = F)






heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)

p<-ComplexHeatmap::Heatmap(heat, col = heatcol,
                           show_heatmap_legend = F,
                           
                           # column setting
                           top_annotation = ha1,
                           column_split = annot.sample$Lineage,column_title = NULL,
                           show_column_names = F,
                           
                           cluster_columns = F,
                           column_title_gp=grid::gpar(fontsize=10),
                           ## row setting
                           cluster_rows =F,
                           #                           right_annotation = ha2,
                           row_title = NULL,
                           show_row_names = T,
                           border = T
                           
                           
                           
)




ht_list <- p 

pdf("../result/2.cluster/kegg/hif.pdf",width = 4,height =3 )
draw(ht_list,
     merge_legend = T,
     heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
     padding = unit(c(2, 3, 2, 5), "mm"))

dev.off()
