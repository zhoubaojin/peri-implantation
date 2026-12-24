#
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
library(tidytext)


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

comlist <- c("E3p5_TE:E3p5_ICM",
             "E4p5_TE:E4p5_ICM",
             "E5p0_TE:E5p0_ICM",
             "E5p5_EXE:E5p5_EPI",
             "E6p5_EXE:E6p5_EPI"
)



df.stat <- data.frame()
for(com in comlist) {
  
  coma <- strsplit(com,":")[[1]][1]
  comb <- strsplit(com,":")[[1]][2]

  to.stat <- df.q %>% 
    filter(class == coma | class == comb)  
  
  
  stat.p <- to.stat  %>%
    mutate(intensity = if_else(sample == unique(to.stat$sample)[1],log2 +0.0001,log2) )%>% 
    group_by(ID) %>% summarise(pvalue.t.test = t.test(intensity ~ class)$p.value,
                               pvalue.w.test = wilcox.test(intensity ~ class)$p.value) %>% 
    mutate(qvalue.t.test = p.adjust(pvalue.t.test,n = length(unique(to.stat$ID))),
           qvalue.w.test = p.adjust(pvalue.w.test,n = length(unique(to.stat$ID))),
    )
  
  stat.0 <- to.stat %>% group_by(ID,class) %>% summarise(mean = mean(log2)) %>% 
    spread(class,mean) %>% select(ID,coma,comb)
  colnames(stat.0) <- c("ID","case","ctrl")
  stat <- stat.0 %>% mutate(ratio= case - ctrl) %>% left_join(stat.p)  %>% mutate(comparison = paste0(coma,"/",comb))
  
  
  
  df.stat <- df.stat %>% bind_rows(stat)
 
  
}

fc <- 1.5
df.reg <- df.stat %>% 
  mutate(time = as.character(str_replace(str_match(comparison,"\\dp\\d"),"p","."))) %>% 
  mutate(regulated = if_else(pvalue.t.test < 0.01 & ratio > log2(fc),"TE-EXE",
                             if_else(pvalue.t.test < 0.01 & ratio < -log2(fc),"ICM-EPI","none"))) %>%
  left_join(fun$protein,by = c("ID"="protein"))



#
# dot plot
# x axis: log10(int)
# y axis: log2(FC)
#

df.log <- df.q %>% 
  filter(class != "Morula") %>% 
  group_by(ID) %>% summarise(mean = mean(int)) 



  
df.rank <- data.frame()
for(c in unique(df.reg$comparison)) {
  df.i <- df.reg %>%
    filter(regulated!="none") %>% 
    filter(comparison == c) %>% left_join(df.log) %>% arrange(desc(mean))
  
  df.i$rank <- 1:nrow(df.i)
  df.i <- df.i %>% mutate(i = rank / nrow(df.i))
  df.rank <- df.rank %>% bind_rows(df.i)
}


out <- df.rank #%>% left_join(fun$protein,by = c("ID" = "protein"))
write.xlsx(out,file = "../result/5.inner-lineage/comparison.xlsx",overwrite = T)


#
# visualization
#

df.rank <- read.xlsx("../result/5.inner-lineage/comparison.xlsx")
df.tf <- read_delim("../result/0.processing/final.tf.txt") 

gap <- 0.2

df.change <- df.rank %>% 
  mutate(time = str_replace_all(str_replace_all(comparison,"_.+",""),"p","."))  %>% 
  mutate(x = if_else(time == "E3.5", i + gap ,
                     if_else(time == "E4.5", 1 + i + 2*gap,
                             if_else(time == "E5.0", 2 + i + 3*gap,
                                     if_else(time == "E5.5", 3+ i +4*gap,
                                             if_else(time == "E6.5",4+ i+ 5*gap,i))))))



num.sig <- df.change %>% group_by(time,comparison,regulated) %>% summarise(n = n()) %>% spread(regulated,n)

df.key <- df.change %>% filter(genename %in% df.tf$Gene) 
df.lab <- df.key %>% group_by(comparison,regulated) %>% top_n(n = 10,wt = - pvalue.t.test)


fc.max <- max(df.change$ratio)
fc.min <- min(df.change$ratio)

col.category <- RColorBrewer::brewer.pal(3,"Set2")
col.time <- RColorBrewer::brewer.pal(length(unique(sample$time)), "YlOrRd")
col.time <- c("grey",ggsci::pal_npg()(5))

al <- 0.2 
p <- 
  ggplot(df.change,aes(x,ratio)) +

  # backgroup
  annotate(geom = "rect",ymin = log2(fc),ymax = fc.max, 
           xmin = c(    gap, 1+2*gap, 2+3*gap, 3+4*gap, 4+5*gap),
           xmax = c(1+1*gap, 2+2*gap, 3+3*gap, 4+4*gap, 5+5*gap),
           fill = col.category[3],alpha = al ) +  
  
  annotate(geom = "rect",ymin = fc.min,ymax = -log2(fc),
           xmin = c(    gap, 1+2*gap, 2+3*gap, 3+4*gap, 4+5*gap),
           xmax = c(1+1*gap, 2+2*gap, 3+3*gap, 4+4*gap, 5+5*gap),
           fill = col.category[2],alpha = al ) +  

  # category
  annotate(geom = "rect",ymin = -log2(fc),ymax = log2(fc),
           xmin = c(    gap, 1+2*gap, 2+3*gap, 3+4*gap, 4+5*gap),
           xmax = c(1+1*gap, 2+2*gap, 3+3*gap, 4+4*gap, 5+5*gap),
           fill = col.time[-1] ) + 
  annotate(geom = "text",x = c(gap+0.5, 2*gap+1.5,3*gap+2.5,4*gap+3.5,5*gap+4.5), y = 0,
           label = c("E3.5","E4.5","E5.0","E5.5","E6.5"),
           col = "white" ) + 
  
  # sig num
 # annotate(geom = "text",x = c(gap+1, 2*gap+2,3*gap+3,4*gap+4,5*gap+5), y = fc.max +0.6,
#           label = paste0(scales::comma(num.sig$`TE-EXE`)),size = 3,col = "#7A84D0",hjust = 1,vjust = 0) + 
#  annotate(geom = "text",x = c(gap+1, 2*gap+2,3*gap+3,4*gap+4,5*gap+5), y = fc.max  ,
#           label = paste0(scales::comma(num.sig$`ICM-EPI`)),size = 3,col = "tomato2",hjust = 1, vjust = 0) + 
  
  
#  annotate(geom = "text",x = 0.2, y = c(fc.max+0.6,fc.max) ,size = 3,
#           label = c("TE-EXP Enriched: ","ICM-EPI Enriched: "), col = c("#7A84D0","tomato2"),hjust = 0, vjust = 0) + 
  
  geom_point(aes(size = -log10(pvalue.t.test)),col = "grey",alpha = 0.25) +
  geom_point(data = df.key,aes(size = -log10(pvalue.t.test)),shape = 21,fill = "red3",show.legend = F) +
  geom_text_repel(data= df.lab,aes(label = genename),size = 3,col = "red4") +
  scale_x_continuous(expand = expansion(mul = c(0.02,0.02))) +
  labs(size = expression(-log[10]*'('*italic(P)*val*')'),
       y = expression(log[2]*'(Fold change)')) +
  
  theme_classic() +
  theme(legend.position = c(0.5,1),legend.direction = "horizontal",legend.background = element_blank(),
        axis.line.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank())



ggsave(p,file = "../result/5.inner-lineage/vol.change.png",width = 10,height = 5)
#ggsave(p,file = "../result/5.inner-lineage/vol.change.pdf",width = 10,height = 5)



# venny

sig.list <- df.reg %>% 
  filter(regulated == "TE-EXE") %>% 
  group_by(time) %>% summarise(sig.pro = list(ID))

sig.pro <- sig.list$sig.pro
names(sig.pro)<- sig.list$time

p1 <- ggVennDiagram::ggVennDiagram(x = sig.pro,label = "count",label_alpha = 0) +
  scale_fill_distiller(palette = "Paired",direction = 1) +
  scale_x_continuous(expand = c(0.2,0.2)) +
  labs(subtitle = "    TE-EXE Enrichment") +
  theme(legend.position = "right") 



sig.list <- df.reg %>% 
  filter(regulated == "ICM-EPI") %>% 
  group_by(time) %>% summarise(sig.pro = list(ID))

sig.pro <- sig.list$sig.pro
names(sig.pro)<- sig.list$time

p2 <- ggVennDiagram::ggVennDiagram(x = sig.pro,label = "count",label_alpha = 0) +
  scale_fill_distiller(palette = "Paired",direction = 1) +
  scale_x_continuous(expand = c(0.2,0.2)) +
  labs(subtitle = "    ICM-EPI Enrichment") +
  theme(legend.position = "right") 

p2 +p1

ggsave(p2,file = "../result/5.inner-lineage/overlap.icm.png",width = 5,height = 5)
ggsave(p1,file = "../result/5.inner-lineage/overlap.te.png",width = 5,height = 5)






list.cell <-  df.q.t %>%
  group_by(ID,class) %>% summarise(mean = mean(int) )%>% ungroup() %>% 
  mutate(is = 1) %>% select(ID,class,is) %>% spread(class,is) %>% 
  select(ID,rev(as.character(unique(sample$class)))) %>% 
  as.data.frame()


list.reg <- df.reg %>%
  filter(regulated == "TE-EXE") %>% mutate(is = 1) %>% 
  select(comparison,ID,is) %>% spread(comparison,is) %>% 
  as.data.frame()


list.reg[,-1][is.na(list.reg[,-1])] <- 0



library(UpSetR)


#png("../result/1.global/1.id.overlap.upset.png",res = 300,units = "cm",height =12,width = 15)
upset(  list.reg,  point.size = 5,
        sets = unique(df.reg$comparison),keep.order = T,
        nintersects = 20,
        order.by = "freq",
        
        
        line.size = 1.5, # 线宽 
        mainbar.y.label = "Overlap proteins",  
        sets.x.label = "Protein count",
        mb.ratio =   c(0.5,0.5),
        text.scale = c(    1.5, # y axis title size
                           1.1, # y axis text size     
                           1.5, # x axis title size    
                           1.1, # x axis text size
                           1.5, # dataset name    
                           1.0  # bar size  
        ),  
        sets.bar.color = col.time[c(2:6)], 
        matrix.color = "#FB9A99", 
        main.bar.color = "#1f77b4", 
        shade.color = "#d0e5f5",  
        shade.alpha = 0.5,  
)




list.reg <- df.reg %>%
  filter(regulated == "ICM-EPI") %>% mutate(is = 1) %>% 
  select(comparison,ID,is) %>% spread(comparison,is) %>% 
  as.data.frame()


list.reg[,-1][is.na(list.reg[,-1])] <- 0



library(UpSetR)


#png("../result/1.global/1.id.overlap.upset.png",res = 300,units = "cm",height =12,width = 15)
upset(  list.reg,  point.size = 5,
        sets = unique(df.reg$comparison),keep.order = T,
        nintersects = 20,
        order.by = "freq",
        
        
        line.size = 1.5, # 线宽 
        mainbar.y.label = "Overlap proteins",  
        sets.x.label = "Protein count",
        mb.ratio =   c(0.5,0.5),
        text.scale = c(    1.5, # y axis title size
                           1.1, # y axis text size     
                           1.5, # x axis title size    
                           1.1, # x axis text size
                           1.5, # dataset name    
                           1.0  # bar size  
        ),  
        sets.bar.color = col.time[c(2:6)], 
        matrix.color = "#FB9A99", 
        main.bar.color = "#1f77b4", 
        shade.color = "#d0e5f5",  
        shade.alpha = 0.5,  
)



#------
# step 2 calculate pathway
#------


count.com <- df.reg %>%  filter(regulated != "none") %>% 
  group_by(comparison,regulated) %>% summarise(count.com = n())

num.bg <- fun$bgnum %>% filter(database == "kegg" ) %>% select(bg) %>% as.numeric()
to.fun <- df.reg %>% 
  filter(regulated != "none") %>% 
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

wb <- createWorkbook()
for(c in unique(to.fun$comparison)) {
  df.i <- to.fun %>% filter(comparison == c ) %>% arrange(pvalue)  %>% filter(regulated == "TE-EXE")
  df.j <- to.fun %>% filter(comparison == c ) %>% arrange(pvalue)  %>% filter(regulated == "ICM-EPI")
  
  addWorksheet(wb,paste0(c,"_te"))
  writeData(wb,paste0(c,"_te"),df.i)
  addWorksheet(wb,paste0(c,"_icm"))
  writeData(wb,paste0(c,"_icm"),df.j)
}


saveWorkbook(wb,"../result/5.inner-lineage//to.pathway.xlsx",overwrite = T)




#
# re-plot pathway
#



df.path<- openxlsx::read.xlsx("../result/5.inner-lineage/select.pathway.xlsx") %>% 
  mutate(time = str_replace_all(str_replace_all(comparison,"_.+",""),"p","."))  %>% 
  separate_rows(sig.pro,sep = ";") %>% 
  group_by(comparison,regulated,level1,level2,termid,term,count.pro,count.term,count.com,count.bg,pvalue,qvalue,time,sig.pro) %>% summarise() %>% ungroup() %>% 
  arrange(sig.pro) %>% 
  group_by(comparison,regulated,level1,level2,termid,term,count.pro,count.term,count.com,count.bg,pvalue,qvalue,time) %>% summarise(sig.pro = paste(sig.pro,collapse = ";"))  
  



n.label <- 5



do.plot <- T

if(do.plot) {
  to.label.1 <- df.path %>% mutate(label=term,type = "2") %>% 
    mutate(label = str_replace(label,"egulation","eg.")) %>% 
    mutate(label = str_replace(label,"metabolism","metab.")) %>% 
    mutate(label = str_replace(label,"signaling pathway","sig. path.")) %>% 
    mutate(label = str_replace(label,"Signaling pathways regulating","Sig. "))  %>% 
    mutate(label = str_replace(label,"Amino sugar and","Amino &")) %>% 
    mutate(label = str_replace(label,"mediated phagocytosis","med. Phago.")) %>%  
    mutate(label = str_replace(label,"and","&")) 
  
  to.label.2 <- df.path %>% mutate(pvalue = 1,label =sig.pro,type = "1")  %>% 
    separate_rows(sig.pro,sep = ";")   %>% 
    arrange(sig.pro)
  
  
  to.label.3 <- to.label.2 %>% 
    group_by(comparison,regulated,term,pvalue,type,time) %>% summarise(n = n())
  
  to.label.4 <- to.label.2 %>% 
    group_by(comparison,regulated,term) %>% top_n(n =n.label,wt = desc(sig.pro)) %>% 
    summarise(label= paste(sig.pro,collapse = ",")) %>% left_join(to.label.3) %>% 
    mutate(label = if_else(n > n.label,paste0(label,"..."),label))
  
  
  to.label <- to.label.1 %>% bind_rows(to.label.4)
  to.label <- data.frame(regulated = c("TE-EXE","ICM-EPI")) %>% left_join(to.label)
  to.label$regulated <- factor(to.label$regulated,levels = unique(to.label$regulated),ordered = T)
  #to.label$term <- factor(to.label$term,levels = unique(to.label$term),ordered = T)
  
  
  
  
  
  col <- col.time[-1]
  
  col.i <- col[1]
  i <- to.label %>% filter(time == "E3.5")
  p1 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand  = expansion(mult  = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*val*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.text.x = element_blank(),
          strip.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  
  col.i <- col[2]
  i <- to.label %>% filter(time == "E4.5")
  p2 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand = expansion(mul = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*value*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.text.x = element_blank(),
          strip.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  col.i <- col[3]
  i <- to.label %>% filter(time == "E5.0")
  p3 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand = expansion(mul = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*val*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.text.x = element_blank(),
          strip.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  
  
  
  col.i <- col[4]
  i <- to.label %>% filter(time == "E5.5")
  p4 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand = expansion(mul = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*val*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.text.x = element_blank(),
          strip.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  
  
  
  col.i <- col[5]
  i <- to.label %>% filter(time == "E6.5")
  p5 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand = expansion(mul = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*val*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.background.y = element_blank(),
          strip.text.x = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  

  p <- p1 + p2 + p3 + p4 + p5 +plot_layout(nrow = 1)
  ggsave(p,file = "../result/5.inner-lineage//stage.function.kegg.up.down.png",width = 10,height = 4.5)
  ggsave(p,file = "../result/5.inner-lineage//stage.function.kegg.up.down.pdf",width = 10,height = 4.5)
  
}







#
do.plot <- T

if(do.plot) {
  to.label.1 <- df.path %>% mutate(label=term,type = "2") %>% 
    mutate(label = str_replace(label,"egulation","eg.")) %>% 
    mutate(label = str_replace(label,"metabolism","metab.")) %>% 
    mutate(label = str_replace(label,"signaling pathway","sig. path.")) %>% 
    mutate(label = str_replace(label,"Signaling pathways regulating","Sig. "))  %>% 
    mutate(label = str_replace(label,"Amino sugar and","Amino &")) %>% 
    mutate(label = str_replace(label,"mediated phagocytosis","med. Phago.")) %>%  
    mutate(label = str_replace(label,"and","&")) 
  
  to.label.2 <- df.path %>% mutate(pvalue = 1,label =sig.pro,type = "1")  %>% 
    separate_rows(sig.pro,sep = ";")   %>% 
    arrange(sig.pro)
  
  
  to.label.3 <- to.label.2 %>% 
    group_by(comparison,regulated,term,pvalue,type,time) %>% summarise(n = n())
  
  to.label.4 <- to.label.2 %>% 
    group_by(comparison,regulated,term) %>% top_n(n =n.label,wt = desc(sig.pro)) %>% 
    summarise(label= paste(sig.pro,collapse = ",")) %>% left_join(to.label.3) %>% 
    mutate(label = if_else(n > n.label,paste0(label,"..."),label))
  
  
  to.label <- to.label.1 %>% bind_rows(to.label.4)
  to.label <- data.frame(regulated = c("TE-EXE","ICM-EPI")) %>% left_join(to.label)
  to.label$regulated <- factor(to.label$regulated,levels = unique(to.label$regulated),ordered = T)
  #to.label$term <- factor(to.label$term,levels = unique(to.label$term),ordered = T)
  
  
  
  
  
  col <- col.time[-1]
  
  col.i <- col[1]
  i <- to.label %>% filter(time == "E3.5")
 # p1 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge",width = 0.1) +
    geom_point(aes(size = count.pro),col = col.i) +
    geom_text(aes(x= 0,label = label,col = type),hjust = 0,position = position_dodge(width = 0.9))+
    
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_continuous(range = c(2,5)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand  = expansion(mult  = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*val*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.text.x = element_blank(),
          strip.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  
  col.i <- col[2]
  i <- to.label %>% filter(time == "E4.5")
  p2 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand = expansion(mul = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*value*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.text.x = element_blank(),
          strip.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  col.i <- col[3]
  i <- to.label %>% filter(time == "E5.0")
  p3 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand = expansion(mul = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*val*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.text.x = element_blank(),
          strip.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  
  
  
  col.i <- col[4]
  i <- to.label %>% filter(time == "E5.5")
  p4 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand = expansion(mul = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*val*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.text.x = element_blank(),
          strip.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  
  
  
  col.i <- col[5]
  i <- to.label %>% filter(time == "E6.5")
  p5 <- 
    ggplot(i,aes(x = -log10(pvalue),
                 y = reorder_within(term,-pvalue,comparison)))+
    geom_bar(alpha = 0.6,stat = "identity",aes(fill = type),
             position = "dodge") +
    geom_text(aes(x= 0,label = label,col = type,size = type),hjust = 0,position = position_dodge(width = 0.9))+
    facet_grid(regulated ~ time,scale = "free_y",space = "free_y") +
    scale_size_manual(values = c(2.5,3)) +
    scale_fill_manual(values = c("grey",col.i)) +
    scale_color_manual(values = c(col.i,"black")) +
    scale_x_continuous(expand = expansion(mul = c(0.01,0.01))) +
    labs(x = expression(-log[10]*'('*italic(P)*val*')')) +
    theme_bw() +
    theme(legend.position = "none",panel.grid = element_blank(),
          strip.background.y = element_blank(),
          strip.text.x = element_blank(),
          axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  
  
  p <- p1 + p2 + p3 + p4 + p5 +plot_layout(nrow = 1)
  ggsave(p,file = "../result/5.inner-lineage//stage.function.kegg.up.down.png",width = 10,height = 4.5)
  ggsave(p,file = "../result/5.inner-lineage//stage.function.kegg.up.down.pdf",width = 10,height = 4.5)
  
}




#----------------------
# step 3protein vs mRNA
#---------------------

col.t <- ggsci::pal_npg()(3)


df <- openxlsx::read.xlsx("../resource//WT_EPI EXE samples_FPKM_matrix.xlsx") 

df.q.rna <- df %>% 
  gather(sample,fpkm,-X1) %>% 
  mutate(class = as.character(str_replace_all(sample,"-\\d$","")))


unig <- unique(df.q.rna$class)





# 3.5

df.ratio.rna <- df.q.rna  %>% 
  filter(class  == "ICM-3.5" | class  == "TE-3.5") %>% 
  group_by(X1,class) %>% summarise(mean = mean(fpkm)) %>% 
  spread(class,mean) %>%
  filter(`TE-3.5` >0 &`ICM-3.5` >0) %>% 
  mutate(fc = `TE-3.5` / `ICM-3.5`)

df.ratio.pro <- df.reg %>% filter(comparison == "E3p5_TE/E3p5_ICM")



ratio.two <- df.ratio.rna %>% 
  inner_join(df.ratio.pro,by= c("X1" = "genename")) %>% 
  mutate(rna = log2(fc),protein = ratio)  %>% 
  filter(protein != 0)




ggplot(ratio.two,aes(protein,rna)) +  
  geom_point(size = 2,col = col.t[1],alpha = 0.1) +
  geom_smooth(method = "lm",col = col.t[1]) +
  # stat_regline_equation(label.y.npc = 0.8) +
  stat_cor(label.y.npc = 0.95)+
  geom_vline(xintercept = 0,lty = 3) +
  geom_hline(yintercept = 0,lty = 3) +
  labs(x = "TE-EXE/ICM-EPI in protein level",y = "TE-EXE/ICM-EPI in mRNA level",color = "") +
  theme_bw() +
 
  theme(panel.grid = element_blank(),
        legend.background = element_blank(),
        legend.position = c(0.2,0.8))

ggsave("../result/5.inner-lineage/mrna_pro/E3.5.png",width = 4,height = 4)
ggsave("../result/5.inner-lineage/mrna_pro/E3.5.pdf",width = 4,height = 4)





# 4.5

df.ratio.rna <- df.q.rna  %>% 
  filter(class  == "Epi-4.5" | class  == "TE-4.5") %>% 
  group_by(X1,class) %>% summarise(mean = mean(fpkm)) %>% 
  spread(class,mean) %>%
  filter(`TE-4.5` >0 &`Epi-4.5` >0) %>% 
  mutate(fc = `TE-4.5` / `Epi-4.5`)

df.ratio.pro <- df.reg %>% filter(comparison == "E4p5_TE/E4p5_ICM")



ratio.two <- df.ratio.rna %>% 
  inner_join(df.ratio.pro,by= c("X1" = "genename")) %>% 
  mutate(rna = log2(fc),protein = ratio)  %>% 
  filter(protein != 0)




ggplot(ratio.two,aes(protein,rna)) +  
  geom_point(size = 2,col = col.t[2],alpha = 0.1) +
  geom_smooth(method = "lm",col = col.t[2]) +
  stat_cor(label.y.npc = 0.95)+
  geom_vline(xintercept = 0,lty = 3) +
  geom_hline(yintercept = 0,lty = 3) +
  labs(x = "TE-EXE/ICM-EPI in protein level",y = "TE-EXE/ICM-EPI in mRNA level",color = "") +
  theme_bw() +
  
  theme(panel.grid = element_blank(),
        legend.background = element_blank(),
        legend.position = c(0.2,0.8))

ggsave("../result/5.inner-lineage/mrna_pro/E4.5.png",width = 4,height = 4)
ggsave("../result/5.inner-lineage/mrna_pro/E4.5.pdf",width = 4,height = 4)





# 5.5

df.ratio.rna <- df.q.rna  %>% 
  filter(class  == "Epi-5.5_invivo" | class  == "ExE-5.5_invivo") %>% 
  group_by(X1,class) %>% summarise(mean = mean(fpkm)) %>% 
  spread(class,mean) %>%
  filter(`Epi-5.5_invivo` >0 &`ExE-5.5_invivo` >0) %>% 
  mutate(fc = `ExE-5.5_invivo` / `Epi-5.5_invivo`)

df.ratio.pro <- df.reg %>% filter(comparison == "E5p5_EXE/E5p5_EPI")



ratio.two <- df.ratio.rna %>% 
  inner_join(df.ratio.pro,by= c("X1" = "genename")) %>% 
  mutate(rna = log2(fc),protein = ratio)  %>% 
  filter(protein != 0)




ggplot(ratio.two,aes(protein,rna)) +  
  geom_point(size = 2,col = col.t[3],alpha = 0.1) +
  geom_smooth(method = "lm",col = col.t[3]) +
  stat_cor(label.y.npc = 0.95)+
  geom_vline(xintercept = 0,lty = 3) +
  geom_hline(yintercept = 0,lty = 3) +
  labs(x = "TE-EXE/ICM-EPI in protein level",y = "TE-EXE/ICM-EPI in mRNA level",color = "") +
  theme_bw() +
  
  theme(panel.grid = element_blank(),
        legend.background = element_blank(),
        legend.position = c(0.2,0.8))

ggsave("../result/5.inner-lineage/mrna_pro/E5.5.png",width = 4,height = 4)
ggsave("../result/5.inner-lineage/mrna_pro/E5.5.pdf",width = 4,height = 4)








