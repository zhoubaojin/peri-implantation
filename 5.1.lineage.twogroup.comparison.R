#--------------------------------------
#
# compare EXE vs EPI and TE vs ICM
#
#--------------------------------------


library(openxlsx)
library(tidyverse)
library(Mfuzz)
library(RColorBrewer)
library(ComplexHeatmap)
library(patchwork)
library(ggpubr)
library(ggrepel)



load("../resource/mouse.uniprot.function.rda")

df.id <- fun$protein %>% mutate(ID = protein)

sample <- read.xlsx("../resource/sample.xlsx") %>% 
  filter(class != "mESC")


df.log10 <- read.xlsx("../result/intensity.xlsx",sheet= "log10")
df.q <- df.log10 %>%  gather(sample,int,-ID,-Gene)  %>% mutate(log2 = log2(10 ^ int)) 
df.q <- sample %>% left_join(df.q,by = "sample")
df.q$sample <- factor(df.q$sample,levels = unique(df.q$sample),ordered = T)



#---------
# step1 statistics
#---------

comlist <- c("TE-EXE:ICM-EPI")



df.stat <- data.frame()
for(com in comlist) {
  
  coma <- strsplit(com,":")[[1]][1]
  comb <- strsplit(com,":")[[1]][2]

  to.stat <- df.q %>% 
    filter(category == coma | category == comb)  
 
  
  stat.p <- to.stat  %>%
    mutate(intensity = if_else(sample == unique(to.stat$sample)[1],log2 +0.0001,log2) )%>% 
    group_by(ID) %>% summarise(pvalue.t.test = t.test(intensity ~ category)$p.value,
                               pvalue.w.test = wilcox.test(intensity ~ category)$p.value) %>% 
    mutate(qvalue.t.test = p.adjust(pvalue.t.test,n = length(unique(to.stat$ID))),
           qvalue.w.test = p.adjust(pvalue.w.test,n = length(unique(to.stat$ID))),
    )
  
  stat.0 <- to.stat %>% group_by(ID,category) %>% summarise(mean = mean(log2)) %>% 
    spread(category,mean) %>% select(ID,coma,comb)
  colnames(stat.0) <- c("ID","case","ctrl")
  stat <- stat.0 %>% mutate(ratio= case - ctrl) %>% left_join(stat.p)  %>% mutate(comparison = paste0(coma,"/",comb))
  
  
  
  df.stat <- df.stat %>% bind_rows(stat)
  
  
}

fc <- 1.5
df.reg <- df.stat %>% 
  mutate(regulated = if_else(qvalue.w.test < 0.01 & ratio > log2(fc),"TE-EXE",
                             if_else(qvalue.w.test < 0.01& ratio < -log2(fc),"ICM-EPI","none")))


df.sig <- df.reg %>% filter(regulated != "none") %>% 
  left_join(fun$protein,by =c("ID"="protein"))




wb <- createWorkbook()
addWorksheet(wb,"DEP")
writeData(wb,"DEP",df.sig)





count.com <- df.sig %>% 
  group_by(comparison,regulated) %>% summarise(count.com = n())

num.bg <- fun$bgnum %>% filter(database == "kegg" ) %>% select(bg) %>% as.numeric()
to.fun <- df.sig %>% 
  mutate(term = kegg_pathway) %>% 
  filter(!is.na(genename)) %>% 
  filter(!is.na(term)) %>% 
  separate_rows(term,sep = ";") %>% 
  separate(term ,into =c("l1","l2","l3"),sep = "\\|\\|") %>% 
  separate(l3,into = c("termid","term"),sep = "::") %>% 
  group_by(comparison,regulated,term) %>% summarise(count.pro = n(),sig.pro = paste(genename,collapse = ";")) %>% 
  left_join(count.com) %>% left_join(fun$term$kegg_pathway) %>% 
  mutate(count.term = bgcount,count.bg = num.bg) %>% 
  group_by(comparison,regulated,level1,level2,termid,term,sig.pro,count.pro,count.term,count.com,count.bg) %>% 
  summarise(pvalue = phyper(count.pro,count.term,count.bg - count.term,count.com,lower.tail = F,log.p = F)) 

to.fun$qvalue <-  p.adjust(to.fun$pvalue,n = nrow(to.fun),method = "BH")
to.fun <- to.fun %>% filter(level1 != "Human Diseases")


addWorksheet(wb,"KEGG")
writeData(wb,"KEGG",to.fun)
#saveWorkbook(wb,"KEGG",file = "../result/5.inner-lineage/twogroup.comparison.xlsx")



#-------
# visualize significant protein
# 1. include morula
# 2. overlap of each time point
#-------

df.sig <- read.xlsx("../result/5.inner-lineage/twogroup.comparison.xlsx")

sample <- read.xlsx("../resource/sample.xlsx") %>% 
  filter(class != "mESC")

file.scale <- read.xlsx("../result/intensity.xlsx",sheet = "zscore") %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample)


file.scale$int[file.scale$int > 3] <- 3
file.scale$int[file.scale$int < -3] <- -3

scale.sample.1 <- file.scale %>%
  filter(category != "ICM-EPI") %>%
  mutate(sample =if_else(class == "Morula",paste0(sample,"_1"),sample)) %>% 
  select(sample,int,ID) %>% spread(sample,int)

scale.sample <- file.scale %>%
  filter(category != "TE-EXE") %>%
  select(sample,int,ID) %>% spread(sample,int) %>% 
  left_join(scale.sample.1)
  



df.sig.g <- df.sig %>% 
  filter(!is.na(genename) ) %>% 
  group_by(genename) %>% top_n(n=1,wt = -pvalue.t.test) 
                
to.heat <- df.sig %>% 
  group_by(regulated) %>% summarise(n=n()) %>% 
  mutate(type = paste0(regulated," Enr. \nn=",n)) %>% ungroup() %>% 
  left_join(df.sig  ) %>% filter(ID %in% df.sig.g$ID) %>% 
  select(ID,genename,type) %>% left_join(scale.sample)

heat <- to.heat %>% select(-ID,-genename,-type) %>% as.matrix()
row.names(heat ) <- to.heat$genename




heatcol <- colorRampPalette(c("steelblue3","white","red3"))(100)


col.time <- brewer.pal(length(unique(sample$time)), "YlOrRd")
names(col.time) <- sort(unique(sample$time),decreasing = F)


a.t <- data.frame(sample = colnames(heat ) ) %>%  
  mutate(time = str_replace(sample,"_.+","")) %>% 
  mutate(time = as.numeric(str_replace(str_replace(time,"E",""),"p",".") )) %>% 
  select(time) %>% as.matrix()
  
row.names(a.t) <- colnames(heat)


a.c <- data.frame(category = c(rep("ICM-EPI",30),rep("TE-EXE",30))) %>% as.matrix()
row.names(a.c) <- colnames(heat)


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

col.reg <- ggsci::pal_npg()(2)
names(col.reg) <- unique(to.heat$type)
  




row_annot_obj1 <- rowAnnotation(reg = anno_block(gp = gpar(fill = c(col.category[1],col.category[2])),
                                                 labels = unique(to.heat$type), 
                                                 labels_gp = gpar(col = "white", fontsize = 10)
                                                 )
                                )


# label gene
df.lab <- read.xlsx("../result/5.inner-lineage/twogroup.select.pathway.xlsx",sheet = "Gene")
df.lab.i <- to.heat %>% mutate(i = 1:nrow(to.heat)) %>% inner_join(df.lab)  %>% 
  mutate(col = if_else(type == "ICM-EPI Enr. \nn=84",col.category[1],col.category[2]))

ha = rowAnnotation(foo = anno_mark(at = df.lab.i$i, 
                                   labels_gp = gpar(col= df.lab.i$col),
                                   labels = df.lab.i$genename,side = "right"
                                   ))

png("../result/5.inner-lineage/twogroup.qvalue0.01.png",units = "cm",res = 300,height = 16,width = 16)

ComplexHeatmap::Heatmap(heat, col = heatcol,
                        heatmap_legend_param=list(title="z-score"),
                        
                        # column setting
                        top_annotation = col_annot_obj,
                        column_split = a.c,
                        show_column_names = F,
                        cluster_columns = F,
                        column_title_gp=grid::gpar(fontsize=10),
                        ## row setting
                        left_annotation = row_annot_obj1,
                        right_annotation = ha,
                      #  row_km = 2,
                        cluster_rows =T,
                        clustering_method_rows = "average",
                        row_split = to.heat$type,
                        row_title = NULL,
                        show_row_names = F,row_names_side = "right",
                        
                        show_heatmap_legend = FALSE,
                        border = T
)  
dev.off()



pdf("../result/5.inner-lineage/twogroup.qvalue0.01.pdf",height = 6,width = 6)

ComplexHeatmap::Heatmap(heat, col = heatcol,
                        heatmap_legend_param=list(title="z-score"),
                        
                        # column setting
                        top_annotation = col_annot_obj,
                        column_split = a.c,
                        show_column_names = F,
                        cluster_columns = F,
                        column_title_gp=grid::gpar(fontsize=10),
                        ## row setting
                        left_annotation = row_annot_obj1,
                        right_annotation = ha,
                        #  row_km = 2,
                        cluster_rows =T,
                        clustering_method_rows = "average",
                        row_split = to.heat$type,
                        row_title = NULL,
                        show_row_names = F,row_names_side = "right",
                        
                        show_heatmap_legend = FALSE,
                        border = T
)  
dev.off()








#------------------------------
# re-plot pathway

df.path<- openxlsx::read.xlsx("../result/5.inner-lineage/twogroup.select.pathway.xlsx",sheet = "KEGG")  %>% 
  arrange(-pvalue) %>% 
  mutate(term = str_replace(term," - .+",""))

df.path$term <- factor(df.path$term,levels = unique(df.path$term),ordered = T)


ggplot(df.path,aes(-log10(pvalue),term,fill = regulated)) +
  geom_bar(stat = "identity",alpha = 0.75,width = 0.8) +
  geom_text(aes(x=0,label = term),hjust = 0,size = 3.5) +
  facet_grid(regulated ~.,scales="free_y",space = "free_y") +
  scale_fill_manual(values = col.category) +
  scale_x_continuous(expand = expansion(mult = c(0.02,0.01)))+
  labs(x=expression(-log[10]*'('*italic(P)*'val)')) +
  theme_bw() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y= element_blank(),
        axis.title.y =  element_blank(),
        strip.text = element_blank(),
        panel.grid = element_blank(),
        legend.position = "none"
    
  )
ggsave("../result/5.inner-lineage/twogroup.qvalue0.01.pathway.png",width = 4,height = 4)
ggsave("../result/5.inner-lineage/twogroup.qvalue0.01.pathway.pdf",width = 4,height = 3.5)




#---------------------------------
# mRNA vs protein
#
# version 1: all type
#---------------------------------


df <- openxlsx::read.xlsx("../resource//WT_EPI EXE samples_FPKM_matrix.xlsx") 

df.q.rna <- df %>% 
  gather(sample,fpkm,-X1) %>% 
  mutate(class = as.character(str_replace_all(sample,"-\\d$",""))) %>% 
  mutate(cate = as.character(str_match(class,"^\\w\\w")))  %>% 
  mutate(cate = if_else(cate == "IC","ICM-EPI",
                        if_else(cate == "Ep","ICM-EPI","TE-EXE")))


unig <- unique(df.q.rna$class)



df.ratio.rna <- 
  df.q.rna  %>% 
  group_by(X1,cate) %>% summarise(mean = mean(fpkm)) %>% 
  spread(cate,mean) %>% mutate(ratio.rna = `TE-EXE` / `ICM-EPI`)




ratio.two <- df.ratio.rna %>% 
  inner_join(df.sig,by= c("X1" = "genename")) %>% 
#  filter(X1 != "Uchl1") %>% 
  mutate(rna = log2(ratio.rna),protein = ratio) %>% 
  mutate(type = if_else(protein >0 & rna > 0, "both.up",
                        if_else(protein <0 & rna <0,"both.down","reverse")))




#-----------------------------------------
# mRNA vs protein
#
# version 2 mRNA with same sample
#-----------------------------------------

df.ratio.rna <- 
  df.q.rna  %>% 
  filter(
           class != "Epi-5.0" & 
           class != "Epi-5.25" &
           class != "Epi-5.5_invitro") %>% 
  filter(class != "ExE-5.5_invitro" ) %>%
  group_by(X1,cate) %>% summarise(mean = mean(fpkm)) %>% 
  spread(cate,mean) %>% mutate(ratio.rna = `TE-EXE` / `ICM-EPI`)




ratio.two <- df.ratio.rna %>% 
  inner_join(df.sig,by= c("X1" = "genename")) %>% 
  #filter(X1 != "Uchl1") %>% 
  mutate(rna = log2(ratio.rna),protein = ratio) %>% 
  mutate(type = if_else(protein >0 & rna > 0, "both.up",
                        if_else(protein <0 & rna <0,"both.down","reverse")))

#p1 <-

p <- ratio.two %>% group_by(type ) %>% summarise(n = n()) %>% 
  mutate(lab = paste0(type," (n=",n,")")) %>% 
  left_join(ratio.two)

col <- ggsci::pal_npg()(3)



ggplot(p,aes(protein,rna)) +  
  geom_point(aes(col = lab),size = 2) +
  geom_smooth(method = "lm") +
  geom_text_repel(aes(label = X1),size = 2.5) +
  # stat_regline_equation(label.y.npc = 0.8) +
  stat_cor(label.y.npc = 0.95)+
  geom_vline(xintercept = 0,lty = 3) +
  geom_hline(yintercept = 0,lty = 3) +
  labs(x = "TE-EXE/ICM-EPI in protein level",y = "TE-EXE/ICM-EPI in mRNA level",color = "") +
  theme_bw() +
  scale_color_manual(values = c(col[2],col[1],col[3])) +
  theme(panel.grid = element_blank(),
        legend.background = element_blank(),
        legend.position = c(0.2,0.8))

# ggsave("../result/5.inner-lineage/twogroup.protein.vs.rna.png",width = 4,height = 4)
# ggsave("../result/5.inner-lineage/twogroup.protein.vs.rna.pdf",width = 4,height = 4)


# 


#-----------------------------------------
# mRNA vs protein
# verison 3 taget
#---------------------------------
file.pro <- read.xlsx("../result/intensity.xlsx",sheet = "log10") %>% 
  gather(sample,log,-ID,-Gene) %>% 
   mutate(int = 10 ^ log) %>% 
  inner_join(sample) %>% 
  left_join(fun$protein,by = c("ID" = "protein")) %>% 
  filter(category != "Morula")

pro.max <- file.pro %>% 
  group_by(ID) %>% summarise(max = max(int)) %>% ungroup() 


df.q.pro <- file.pro %>% 
  left_join(pro.max) %>% mutate(relabun = int/max) %>% 
  group_by(genename) %>% top_n(n=1,wt = ID) %>% ungroup() %>% 
  mutate(gene = genename,exp = "protein") %>% 
  select(gene,relabun,time,category,exp)


rna.nor <- df.q.rna %>% 
  filter(
           class != "Epi-5.0" & 
           class != "Epi-5.25" &
           class != "Epi-5.5_invitro") %>% 
  filter(class != "ExE-5.5_invitro" )  %>% 
  mutate(time = as.numeric(str_replace_all(str_replace(str_replace_all(class,"_invivo",""),"_invitro",""),"\\w+-","")) ) 
  

rna.max <- rna.nor %>% 
  group_by(X1) %>% summarise(max = max(fpkm)) %>% ungroup()

df.q <- rna.nor %>% 
  left_join(rna.max) %>% 
  mutate(gene = X1,relabun = fpkm/max,category = cate,exp = "mRNA") %>% 
  select(gene,relabun,time,category,exp) %>% 
  bind_rows(df.q.pro)






df.tar <- data.frame(
  gene = c("Cdx2","Hic2","Gata3","Tead4","Irf6","Krt18",
           "Sox2","Pou5f1","Pou2f3","Kdm5b","Esrrb","Otx2")
  ) %>% 
  left_join(df.q)

df.tar$gene <- factor(df.tar$gene,levels = unique(df.tar$gene),ordered = T)

ggplot(df.tar,aes(time,relabun,col = category)) +
 # geom_point(aes(shape = exp),size = 1) +
  geom_smooth(aes(linetype = exp),se = F) +
  #annotate(geom = "rect",fill = "green3",alpha = 0.1,xmin = -Inf,xmax = 5.1,ymin = -Inf,ymax = Inf) +
  #annotate(geom = "rect",fill = "red",alpha = 0.1,xmin = 5.1,xmax = Inf,ymin = -Inf,ymax = Inf) +
  
  facet_wrap(  gene ~.,scales = "free",nrow = 2) +
  scale_color_manual(values = col.category) +
  scale_linetype_manual(values = c(3,1)) +
 # scale_shape_manual(values = c(1,2)) +
  labs(y = "Relative abundance",x = "Time (d)",col = "Lineage",
       linetype = "Expression\nlevel") +
  theme_classic() +
  theme(axis.line.x =  element_line(),
        strip.background = element_blank())

ggsave("../result/5.inner-lineage/mrna_pro/select.geng.pdf",width = 12,height = 4)
ggsave("../result/5.inner-lineage/mrna_pro/select.geng.png",width = 12,height = 4)




