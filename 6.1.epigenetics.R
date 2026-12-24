#------------------------------
# Figure A. epigenetic factor analysis
#
# 1. DNA and histone earser and writer, reader were excluded
# 2. heatmap for visulization
#------------------------------
library(ggpubr)
library(tidyverse)
library(openxlsx)
library(ComplexHeatmap)
library(RColorBrewer)
library(patchwork)



sample <- read.xlsx("../resource/sample.xlsx") %>% 
  filter(class != "mESC")



col.sampleclass <- c("grey",brewer.pal(10, "Paired"))
names(col.sampleclass) <- c("Morula",sort(as.character(unique(sample$class)))[-11])

col.category <- brewer.pal(3, "Set2")[-1]
names(col.category) <- c("ICM-EPI","TE-EXE")



df.cluster <- read.xlsx("../result/2.cluster/cluster.xlsx")

# each sample
df.log10 <- read.xlsx("../result/intensity.xlsx",sheet= "zscore") 
df.q <- df.log10 %>%  gather(sample,int,-ID,-Gene) %>% 
  inner_join(sample)


# each class
sample.class <- read.xlsx("../resource/sample.xlsx") %>% 
  group_by(class,time,category) %>% summarise() %>% ungroup() %>% filter(class != "mESC") %>% 
  mutate(category =str_replace(category,"Morula","ICM-EPI")) %>% 
  bind_rows(data.frame(class = "Morula_1",category = "TE-EXE",time = 2.5)) %>% 
  arrange(category,time)




df.q.class <- df.cluster %>% 
  select(Cluster,genename,ID,sample.class$class[-7]) %>% 
  mutate(Morula_1 = Morula) %>% relocate(Morula_1,.before = E3p5_TE) 



# tf, cof, chr
df.tf <- read_delim("../result/0.processing/final.tf.txt") %>% mutate(type = "Transcription factor")
df.cof <- read_delim("../result/0.processing/final.cof.txt") %>% mutate(type = "Transcription Co-factor")
df.chr <- read_delim("../result/0.processing/final.chr.txt") %>% mutate(type = "Chromatin Remodeling Factors")

df.type <- df.tf %>% 
  bind_rows(df.cof) %>% 
  bind_rows(df.chr)

df.mean <- df.q %>% 
  group_by(class,ID) %>% summarise(mean= mean(int)) %>% 
  inner_join(df.type)


df.count <- df.mean %>% group_by(type,ID) %>% summarise() %>% group_by(type) %>% summarise(n=n()) %>% 
  mutate(countn = paste0(type," (n=",n,")")) %>% arrange(desc(n))


to.p <- data.frame(class = unique(sample$class)) %>% 
  left_join(df.mean)

to.p <- df.count %>% left_join(to.p)
to.p$class  <- factor(to.p$class,levels = unique(to.p$class),ordered = T)
to.p$countn <- factor(to.p$countn,levels = unique(to.p$countn),ordered = T)



ggplot(to.p,aes(class,mean,col = class))  +
  geom_boxplot(outliers = F) +
  geom_line(aes(group = ID),colour = "grey",alpha = 0.1,linewidth = 0.1,show.legend = F) +
  geom_jitter(alpha = 0.2,width = 0.1,size = 1) +
  facet_wrap(countn~.,ncol = 1,scale = "free") +
  stat_compare_means(comparisons = list(c("E3p5_ICM","E3p5_TE")),method = "t.test",paired = T,label = "p.signif") +
  stat_compare_means(comparisons = list(c("E4p5_ICM","E4p5_TE")),method = "t.test",paired = T,label = "p.signif") +
  stat_compare_means(comparisons = list(c("E5p0_ICM","E5p0_TE")),method = "t.test",paired = T,label = "p.signif") +
  stat_compare_means(comparisons = list(c("E5p5_EPI","E5p5_EXE")),method = "t.test",paired = T,label = "p.signif") +
  stat_compare_means(comparisons = list(c("E6p5_EPI","E6p5_EXE")),method = "t.test",paired = T,label = "p.signif") +
  scale_color_manual(values = col.sampleclass) +
  scale_y_continuous(expand = expansion(mult  = c(0.1,0.2)))+
  labs(x = "",y = "Z-score",col = "") +
  theme_bw() +
  theme(axis.text.x = element_blank(),axis.ticks.x = element_blank(),
        strip.background = element_blank(),
        panel.grid = element_blank()) 





ggsave("../result/6.key-gene/tf.cf.chr.png",width = 5,height = 5)
ggsave("../result/6.key-gene/tf.cf.chr.pdf",width = 5,height = 5)



aaaa

#--------------------------
# epigenetics
#
# 1. line plot
# 2. heatmap
#
#--------------------------

df.chr <- read_delim("../result/0.processing/final.chr.txt") 
df.epi <- df.chr %>% filter(epigenetic_type == "DNA methyltransferase" |
                              epigenetic_type == "DNA demethylation" |
                              epigenetic_type == "HAT" |
                              epigenetic_type == "HDAT" |
                              epigenetic_type == "HMT" |
                              epigenetic_type == "HDM" 
                              
                              )



to.heat <- df.q.class %>% filter(ID %in% df.epi$ID) %>% arrange(Cluster)

heat <- to.heat %>% select(-ID,-Cluster,-genename) %>% as.matrix()
row.names(heat) <- to.heat$genename

heat[heat > 2] <- 2
heat[heat < -2] <- -2

a.c <- data.frame(category = c(rep("ICM-EPI",6),rep("TE-EXE",6))) %>% as.matrix()
row.names(a.c) <- colnames(heat)

a.t <- data.frame(time = c(rep(c(2.5,3.5,4.5,5.0,5.5,6.5),2)))%>% as.matrix()
row.names(a.c) <- colnames(heat)


# set sample annote color
col.time <- brewer.pal(length(unique(sample$time)), "YlOrRd")
names(col.time) <- c(2.5,3.5,4.5,5.0,5.5,6.5)
col.category <- brewer.pal(3, "Set2")[-1]
names(col.category) <- c("ICM-EPI","TE-EXE")


annotcol <- list(category = col.category, time = col.time)


col_annot_obj = HeatmapAnnotation(category = a.c,time = a.t, col =  annotcol,
                                  border = F,
                                  show_annotation_name = F,
                                  show_legend = F,
                                  annotation_legend_param = list(time = list(ncol = 1),
                                                                 category = list(ncol = 1))
)


col1 <- colorRampPalette(RColorBrewer::brewer.pal(9,"Spectral"))
col.cl <- col1(11)
names(col.cl) <- unique(to.heat$Cluster)
 
row_annot_obj <- rowAnnotation(
  Cluster = anno_simple(to.heat$Cluster, col = col.cl,border = T),
  annotation_name_side = "top"
)

heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)



p <-
  

  ComplexHeatmap::Heatmap(heat, col = heatcol,
                          heatmap_legend_param=list(title="z-score"),
                          
                          # column setting
                          top_annotation = col_annot_obj,
                          column_split = sample.class$category,
                          show_column_names = F,
                          cluster_columns = F,
                          column_title_gp=grid::gpar(fontsize=10),
  
                          ## row setting
                          #left_annotation = row_annot_obj1,
                          right_annotation = row_annot_obj,
                          cluster_rows =F,
                          
                          row_split = to.heat$Cluster,
                          row_title = NULL,
                          show_row_names = T,row_names_side = "right",
                          
                          show_heatmap_legend = T,
                          border = T
  )


heat.a.cl = Legend(labels = unique(annot.gene$Cluster), title = "cluster",
                     legend_gp = gpar(fill = col.cl),ncol = 1)
  
  
  
pdf("../result/6.key-gene/complexheatmap.legend.pdf",width = 4,height = 6)
draw(p,
       annotation_legend_list = list(heat.a.cl),
       merge_legend = T,
       heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
       padding = unit(c(2, 3, 2, 5), "mm"))
dev.off()





#-----------
# Figure B. DNA methylation
# 1. profiling
# 2. detect early 1c-morula
#-------
  
  
  
  
  
  
# type DNA

df.dna <- df.epi %>% filter(epigenetic_type == "DNA methyltransferase" |
                              epigenetic_type == "DNA demethylation")  %>% 
  filter(Gene != "Mgmt")
to.heat <- df.q.class %>% filter(ID %in% df.dna$ID) %>% arrange(Cluster)
  
heat <- to.heat %>% select(-ID,-Cluster,-genename) %>% as.matrix()
row.names(heat) <- to.heat$genename
  
heat[heat > 2] <- 2
heat[heat < -2] <- -2

#pdf("../result/6.key-gene/epi.dna.pdf",width = 4,height = 2)
ComplexHeatmap::Heatmap(heat, col = heatcol,
                        heatmap_legend_param=list(title="z-score"),
                        
                        # column setting
                        top_annotation = col_annot_obj,
                        column_split = sample.class$category,
                        show_column_names = F,
                        cluster_columns = F,
                        column_title_gp=grid::gpar(fontsize=10),
                        
                        ## row setting
                        #left_annotation = row_annot_obj1,
                        #right_annotation = row_annot_obj2,
                        cluster_rows =F,
                        
                       # row_split = to.heat$Cluster,
                        row_title = NULL,
                        show_row_names = T,row_names_side = "right",
                        
                        show_heatmap_legend = T,
                        border = T
)

dev.off()



#---------liu zhen
file.int <- read.xlsx("../result/intensity.xlsx",sheet= "log10") %>% 
  gather(sample,log,-ID,-Gene) %>% 
  mutate(int = 10^log)




to.per <- file.int %>% 
  group_by(Gene,ID) %>% summarise(max = max(int)) %>% left_join(file.int) %>%mutate(per = int/max) %>% 
  left_join(sample) 

to.per.0 <- to.per %>% filter(category == "Morula") %>% mutate(category = str_replace(category,"Morula","TE-EXE"))

rel.this <- to.per %>% 
  mutate(category = str_replace(category,"Morula","ICM-EPI")) %>% 
  bind_rows(to.per.0) %>% 
  mutate(data = "This study") %>% 
  mutate(nclass = if_else(time == 2.5, "Mor",paste0("Blast_",time)))


mean.this <- rel.this %>% group_by(data,category,time,nclass,Gene,ID) %>% summarise(mean = mean(per))






file.m <- read.xlsx("../resource//publish/mmc1.xlsx",sheet = "Mouse_log2_normalized_withQC") %>% 
  select(-contains("MII"))

df.m.m <- file.m %>%
  gather(sample,log,-Gene_Name) %>% 
  mutate(int = 2^log) %>% 
  mutate(nclass = str_replace(sample,"_Rep\\d$","")) %>% 
  mutate(nclass = str_replace(nclass,"Blast","Blast_3.5")) %>% 
  filter(log>0)  



rel.mouse <- df.m.m %>% 
  group_by(Gene_Name) %>% mutate(max = max(int)) %>% 
  left_join(df.m.m) %>% mutate(per = int/max)  %>% mutate(category = "Zygote-Morula") %>% 
  mutate(Gene = Gene_Name)




mean.mouse <- rel.mouse %>% group_by(category,Gene,nclass) %>% summarise(mean = mean(per))



merge.each <- rel.mouse %>% bind_rows(rel.this)

to.p <- merge.each %>% filter(Gene == "Dnmt1" | Gene == "Tet2")
to.p$category <- factor(to.p$category,levels = unique(to.p$category),ordered = T)
to.p$nclass <- factor(to.p$nclass,levels = unique(to.p$nclass),ordered = T)

p1 <-
  ggplot(to.p,aes(nclass,per,col = category)) +
  geom_boxplot(position = position_dodge(width = 0.05))+
  geom_smooth(aes(group = category),se = F) +
  geom_point()  +
  facet_wrap(Gene~.,ncol = 1) +
  scale_color_brewer(palette = "Set2") +
  labs(x = "",y = "Relative intensity",col= "") +
  scale_y_continuous(expand = expansion(mult = c(0.1,0.2)),n.breaks = 3) +
  theme_bw() +
  theme(legend.position = "top",panel.grid = element_blank(),
          axis.text.x = element_text(angle = 60,hjust = 1),
        strip.background = element_blank())



to.p <- merge.each %>% filter(Gene == "Dnmt3l" | Gene == "Tet1") %>% 
  filter(category != "Zygote-Morula")
to.p$category <- factor(to.p$category,levels = unique(to.p$category),ordered = T)
to.p$nclass <- factor(to.p$nclass,levels = unique(to.p$nclass),ordered = T)

p2 <-
  ggplot(to.p,aes(nclass,per,col = category)) +
  geom_boxplot(position = position_dodge(width = 0.05))+
  geom_smooth(aes(group = category),se = F) +
  geom_point()  +
  stat_compare_means(aes(group =category ),label = "p.signif",hide.ns = T,method = "t.test",size = 3) +
  facet_wrap(Gene~.,ncol = 1) +
  scale_color_manual(values = col.category) +
  labs(x = "",y = "Relative intensity",col= "") +
  scale_y_continuous(expand = expansion(mult = c(0.1,0.2)),n.breaks = 3) +
  theme_bw() +
  theme(legend.position = "none",panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60,hjust = 1),
        strip.background = element_blank())




p1 /p2 
ggsave("../result/6.key-gene/dna.pdf",width = 3.5,height = 9)







merge.each <- rel.mouse %>% bind_rows(rel.this)


to.p <- data.frame(Gene = c("Dnmt1","Tet2","Dnmt3l","Tet1") )%>% left_join(merge.each ) %>% 
  mutate(fil = if_else(category == "Zygote-Morula" & Gene == "Dnmt3l","is","no")) %>% 
  filter(fil != "is")

to.p$category <- factor(to.p$category,levels = unique(to.p$category),ordered = T)
to.p$nclass <- factor(to.p$nclass,levels = unique(to.p$nclass),ordered = T)
to.p$Gene <-factor(to.p$Gene,levels = unique(to.p$Gene),ordered = T)

#p1 <-
  ggplot(to.p,aes(nclass,per,col = category)) +
  geom_boxplot(position = position_dodge(width = 0.05))+
  geom_smooth(aes(group = category),se = F) +
  geom_point()  +
  facet_wrap(Gene~.,nrow = 1,scale = "free") +
  scale_color_brewer(palette = "Set2") +
  labs(x = "",y = "Relative intensity",col= "") +
  scale_y_continuous(expand = expansion(mult = c(0.1,0.2)),n.breaks = 3) +
  theme_bw() +
  theme(legend.position = "right",panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60,hjust = 1),
        strip.background = element_blank())


ggsave("../result/6.key-gene/dna.pdf",width = 12,height = 3)
  
  




# treb
to.p <- merge.each %>% filter(Gene == "Tfeb" )
to.p$category <- factor(to.p$category,levels = unique(to.p$category),ordered = T)
to.p$nclass <- factor(to.p$nclass,levels = unique(to.p$nclass),ordered = T)

#p1 <-
  ggplot(to.p,aes(nclass,per,col = category)) +
  geom_boxplot(position = position_dodge(width = 0.05))+
  geom_smooth(aes(group = category),se = F) +
  geom_point()  +
  facet_wrap(Gene~.,ncol = 1) +
  scale_color_brewer(palette = "Set2") +
  labs(x = "",y = "Relative intensity",col= "") +
  scale_y_continuous(expand = expansion(mult = c(0.1,0.2)),n.breaks = 3) +
  theme_bw() +
  theme(legend.position = "top",panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60,hjust = 1),
        strip.background = element_blank())



  
#------
# Figure C. histone
# 1. heatmap
# 2
#------
  




df.epi <- read.xlsx("../result/0.processing/histone_modification_sites.xlsx",sheet = "Histone_modification_sites") %>% 
  filter(Gene  %in% df.q.class$genename)


df.epi.count <- df.epi %>% separate_rows(Histone.Modification.Sites,sep = "; ") %>%
  mutate(site =str_match(Histone.Modification.Sites,"H\\d+K\\d+")) %>% 
  filter(!is.na(site))


filter.epi <- df.epi.count %>% group_by(site) %>% summarise(n=n())  %>% filter(n>=5) %>% 
  inner_join(df.epi.count)





#--------------------
#
# HAT and HMT
#
#--------------------

df.writer <- filter.epi %>% filter(Epigenetic.Type == "HMT" | Epigenetic.Type == "HAT")
to.heat <- df.q.class %>% filter(genename %in% df.writer$Gene) %>% arrange(Cluster,genename)


col1 <- colorRampPalette(RColorBrewer::brewer.pal(9,"Spectral"))
col.cl <- col1(11)
names(col.cl) <- c(paste0("0",c(1:9)),"10","11")

row_annot_obj <- rowAnnotation(
  Cluster = anno_simple(to.heat$Cluster, col = col.cl,border = T),
  annotation_name_side = "top"
)

heat <- to.heat %>% select(-ID,-Cluster,-genename) %>% as.matrix()
row.names(heat) <- to.heat$genename

heat[heat > 2] <- 2
heat[heat < -2] <- -2

pdf("../result/6.key-gene/epi.writer.pdf",width = 4,height = 7)
#png("../result/6.key-gene/epi.writer.png",units = "cm",width = 9,height = 14,res = 300)
ComplexHeatmap::Heatmap(heat, col = heatcol,
                        
                        # column setting
                        top_annotation = col_annot_obj,
                        column_split = sample.class$category,
                        show_column_names = F,
                        cluster_columns = F,
                        column_title_gp=grid::gpar(fontsize=10),
                        
                        ## row setting
                        #left_annotation = row_annot_obj1,
                        right_annotation = row_annot_obj,
                        cluster_rows =F,
                        
                        
                        row_split = to.heat$Cluster,
                        row_title = NULL,
                        show_row_names = T,row_names_side = "right",
                        
                        show_heatmap_legend = F,
                        border = T
)

dev.off()





# HAT and HMT
df.writer <- filter.epi %>% filter(Epigenetic.Type == "HDAT" | Epigenetic.Type == "HDM")
to.heat <- df.q.class %>% filter(genename %in% df.writer$Gene) %>% arrange(Cluster,genename)



row_annot_obj <- rowAnnotation(
  Cluster = anno_simple(to.heat$Cluster, col = col.cl,border = T),
  annotation_name_side = "top"
)


heat <- to.heat %>% select(-ID,-Cluster,-genename) %>% as.matrix()
row.names(heat) <- to.heat$genename

heat[heat > 2] <- 2
heat[heat < -2] <- -2

pdf("../result/6.key-gene/epi.earaser.pdf",width = 4,height = 7)
#png("../result/6.key-gene/epi.earaser.png",units = "cm",width = 9,height = 14,res = 300)
ComplexHeatmap::Heatmap(heat, col = heatcol,
                        
                        # column setting
                        top_annotation = col_annot_obj,
                        column_split = sample.class$category,
                        show_column_names = F,
                        cluster_columns = F,
                        column_title_gp=grid::gpar(fontsize=10),
                        
                        ## row setting
                        left_annotation = row_annot_obj,
                        #right_annotation = row_annot_obj2,
                        cluster_rows =F,
                        
                        
                        row_split = to.heat$Cluster,
                        row_title = NULL,
                        show_row_names = T,row_names_side = "left",
                        
                        show_heatmap_legend = F,
                        border = T
)

dev.off()




out.link <- filter.epi %>% 
  mutate(source = site,target = Gene) %>% group_by(source,target) %>% summarise()

node <- filter.epi %>% mutate(name = site,value = "histone") %>% group_by(name,value) %>% summarise()

out.note <- filter.epi %>% mutate(name = Gene,value = Epigenetic.Type) %>% 
  group_by(name,value) %>% summarise() %>% bind_rows(node)

write.table(x = out.link,file = "../result/6.key-gene/histone.link.txt",row.names = F,sep = "\t",quote = F)
write.table(x = out.note,file = "../result/6.key-gene/histone.node.txt",row.names = F,sep = "\t",quote = F)


to.heat <- df.q.class %>% filter(ID %in% df.dna$ID) %>% arrange(Cluster)

heat <- to.heat %>% select(-ID,-Cluster,-genename) %>% as.matrix()
row.names(heat) <- to.heat$genename

heat[heat > 2] <- 2
heat[heat < -2] <- -2

pdf("../result/6.key-gene/epi.dna.pdf",width = 4,height = 2)
ComplexHeatmap::Heatmap(heat, col = heatcol,
                        heatmap_legend_param=list(title="z-score"),
                        
                        # column setting
                        top_annotation = col_annot_obj,
                        column_split = sample.class$category,
                        show_column_names = F,
                        cluster_columns = F,
                        column_title_gp=grid::gpar(fontsize=10),
                        
                        ## row setting
                        #left_annotation = row_annot_obj1,
                        #right_annotation = row_annot_obj2,
                        cluster_rows =F,
                        
                         row_split = to.heat$Cluster,
                        row_title = NULL,
                        show_row_names = T,row_names_side = "right",
                        
                        show_heatmap_legend = T,
                        border = T
)

dev.off()



