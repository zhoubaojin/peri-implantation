#
# step1 significant to legend and receptor
# step2 signifcant to poor quality and low quality 
#




library(tidyverse)
library(openxlsx)
library(ggpubr)



load("../resource//CellChatDB.mouse.rda")
file.inter <- CellChatDB.mouse$interaction 
df.inter <- file.inter %>%  
  separate_rows(ligand.symbol,sep = ", ") %>% 
  separate_rows(receptor.symbol,sep = ", ") %>% 
  group_by(receptor.symbol,ligand.symbol) %>% summarise() %>% ungroup() %>% 
  filter(receptor.symbol != "") %>% 
  mutate(self = if_else(receptor.symbol ==ligand.symbol,1,2 )) #%>% filter(self ==2 )




file.sig <- read.xlsx("../result/5.inner-lineage/comparison.xlsx") 
  
unique.sig <- file.sig %>% group_by(genename) %>% summarise() %>% ungroup() %>% filter(!is.na(genename))






time.lig <- file.sig %>% 
  filter(genename %in% df.inter$ligand.symbol) %>% 
  group_by(time,regulated) %>% summarise(n=n())

time.rep <- file.sig %>% 
  filter(genename %in% df.inter$receptor.symbol) %>% 
  group_by(time,regulated) %>% summarise(n=n())


time.sig.pro <- file.sig %>%
  filter(genename %in% c(df.inter$receptor.symbol,df.inter$ligand.symbol)) %>% 
  group_by(time,regulated,genename)  %>% summarise() %>% mutate(node = paste0(time,"-",genename))





df.type <- time.sig.pro %>% filter(genename%in% df.inter$receptor.symbol) %>% 
  mutate(type = "receptor") %>% 
  select(node,type) %>% full_join(time.sig.pro) %>% 
  mutate(type = if_else(is.na(type),"ligand",type)) %>% 
  mutate(group = paste0(time,"-",type)) 






# stat 
df.stat <- df.type %>% 
  mutate(time = paste0("E",time)) %>% 
  group_by(time,regulated,type )%>% summarise(n=n()) %>% 
  mutate(n = if_else(type == "ligand",n,-n))

lab.b <- df.stat %>% filter(type == "ligand")
lab.a <- df.stat %>% filter(type == "receptor")

col.lineage <- RColorBrewer::brewer.pal(3,"Set2")[c(2,3)]

ggplot(df.stat,aes(time,n,fill = regulated)) +
  geom_col(position = position_dodge(),col= "black") +
  geom_text(data=lab.a,aes(label = abs(n)),position = position_dodge(width = 1),vjust = 1.5)+
  geom_text(data=lab.b,aes(label = abs(n)),position = position_dodge(width = 1),vjust = -.5)+
  annotate(geom = "text",x ="E3.5",y = 18,label = "Ligands")+
  annotate(geom = "text",x ="E3.5",y = -18,label = "Receptors")+
  scale_fill_manual(values = col.lineage) +
  scale_y_continuous(labels = abs) +
  labs(fill = "",x = "",y="Count")+
  theme_minimal() +
  theme(
    axis.line.y = element_line(),
    panel.grid = element_blank(),
    axis.ticks.y = element_line(),
    legend.position = "top",
    legend.background = element_blank()) 


ggsave("../result/5.inner-lineage/ligand_receptor/count.pdf",width = 3.5,height = 3.5)


#aaa


link.1 <- df.type %>% mutate(from = group,to = node) %>% 
  group_by(from,to) %>% summarise() %>% mutate(type = "belong")




ttt <- unique(time.sig.pro$time)[1]
to.link <- df.type %>% filter(time == ttt)
link.2 <- df.inter %>%
  filter(ligand.symbol %in% to.link$genename ) %>% 
  filter(receptor.symbol %in% to.link$genename )  %>% 
  mutate(from = paste0(ttt,"-",ligand.symbol),
         to  =  paste0(ttt,"-",receptor.symbol)) %>% 
  select(from,to) %>% mutate(type = "inter")


ttt <- unique(time.sig.pro$time)[2]
to.link <- df.type %>% filter(time == ttt)
link.3 <- df.inter %>%
  filter(ligand.symbol %in% to.link$genename ) %>% 
  filter(receptor.symbol %in% to.link$genename )  %>% 
  mutate(from = paste0(ttt,"-",ligand.symbol),
         to  =  paste0(ttt,"-",receptor.symbol)) %>% 
  select(from,to) %>% mutate(type = "inter")


ttt <- unique(time.sig.pro$time)[3]
to.link <- df.type %>% filter(time == ttt)
link.4 <- df.inter %>%
  filter(ligand.symbol %in% to.link$genename ) %>% 
  filter(receptor.symbol %in% to.link$genename )  %>% 
  mutate(from = paste0(ttt,"-",ligand.symbol),
         to  =  paste0(ttt,"-",receptor.symbol)) %>% 
  select(from,to) %>% mutate(type = "inter")


ttt <- unique(time.sig.pro$time)[4]
to.link <- df.type %>% filter(time == ttt)
link.5 <- df.inter %>%
  filter(ligand.symbol %in% to.link$genename ) %>% 
  filter(receptor.symbol %in% to.link$genename )  %>% 
  mutate(from = paste0(ttt,"-",ligand.symbol),
         to  =  paste0(ttt,"-",receptor.symbol)) %>% 
  select(from,to) %>% mutate(type = "inter")


ttt <- unique(time.sig.pro$time)[5]
to.link <- df.type %>% filter(time == ttt)
link.6 <- df.inter %>%
  filter(ligand.symbol %in% to.link$genename ) %>% 
  filter(receptor.symbol %in% to.link$genename )  %>% 
  mutate(from = paste0(ttt,"-",ligand.symbol),
         to  =  paste0(ttt,"-",receptor.symbol)) %>% 
  select(from,to) %>% mutate(type = "inter")





out.link <- link.1 %>% bind_rows(link.2,link.3,link.4,link.5,link.6)


node.size.1 <-  bind_rows(link.2,link.3,link.4,link.5,link.6) %>% 
  group_by(from) %>% summarise(size = n())%>% mutate(node = from) 
node.size.2 <-  bind_rows(link.2,link.3,link.4,link.5,link.6) %>% 
  group_by(to) %>% summarise(size = n()) %>% mutate(node = to) %>% 
  bind_rows(node.size.1) %>% group_by(node) %>% summarise(size = sum(size) +1)




node.col.size <- df.type %>% 
  group_by(node,type,regulated) %>% summarise() %>% left_join(node.size.2) %>% 
  mutate(size = if_else(is.na(size),1,size))
  


out.node <- df.type %>% 
  mutate(regulated = time,node = group,type = "time") %>% 
  group_by(node,regulated,type) %>% summarise() %>% ungroup() %>% mutate(size = 10) %>% 
  bind_rows(node.col.size)

write.table(out.link,file = "../result/5.inner-lineage/ligand_receptor/links.txt",row.names = F,quote = F,sep = "\t")
write.table(out.node,file = "../result/5.inner-lineage/ligand_receptor/nodes.txt",row.names = F,quote = F,sep = "\t")


###########
# time
# 3,5











#---------------------
#
#---------------------

df.heatmap <- read_delim("../result/5.inner-lineage/spatial/subregion.tsv") %>% 
  select(id,contains("mean")) %>% 
  gather(reg,int,-id) %>% 
  mutate(reg = str_replace(reg,":.+","")) 

df.per <- df.heatmap %>% group_by(id) %>% summarise(max = max(int)) %>% 
  left_join(df.heatmap) %>% mutate(per = int/max)



df.type <- read_delim("../result/5.inner-lineage/spatial/cell.xls",delim = "\t")

to.p <- df.type %>%
  left_join(df.per,by = c("class" = "reg") ) %>% 
  mutate(lineage = if_else(is.na(lineage),"Uterus",lineage))


to.p$class <- factor(to.p$class,levels = unique(to.p$class),ordered = T)  
to.p$lineage <- factor(to.p$lineage,levels = unique(to.p$lineage),ordered = T)

ggplot(to.p,aes(id,class,fill  = per)) +
  geom_tile() +
  scale_y_discrete(position = "right") +
  theme_minimal() +
  labs(fill = "Relative intensity") +
  facet_grid(lineage ~.,scale = "free",space = "free") +
  scale_fill_gradientn(colors = c("#0c1b44", "#58256d", "#c63b6e", "#fc9f36", "#fbfb4c"))+
  theme(
        legend.position = "none",
        panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        strip.text = element_blank(),
        axis.text.y.right = element_text(hjust = 0,colour = "white"),
        axis.text.x = element_text(angle = 60,hjust = 1,colour = "white"))

ggsave("../result/5.inner-lineage/spatial/heatmap.pdf",width = 3,height = 3)
#,
 #       strip.text.y = element_text(angle = 0,hjust = 0))
  





#------
#
# human embryo
#
#------
sample.emb <- read.xlsx("../resource/publish/mmc7.xlsx") %>% 
  mutate(Cluster = str_replace_all(Cluster,"PQ","Poor-quality")) %>% 
  mutate(Cluster = str_replace_all(Cluster,"GQ","Good-quality"))
q.emb <- read.xlsx("../resource/publish/mmc7.xlsx",sheet = "Normalized_withQC")



df.q <- q.emb %>% 
  gather(Embryo_ID,int,-Gene_name) %>% 
  left_join(sample.emb)



select <- c("LAMA1", "LAMB1","LAMC1","COL4A2",
            "ITGA5","ITGA7","ITGB3","ITGAV",
            "ITGA3","ITGA6","F11R","OCLN",
            "CDH1","CDH5",
            "L1CAM","APOA1","APOA2","APOA4","APOB")
df.tar <- df.q %>% 
  filter(Gene_name %in% select)


ggplot(df.tar,aes(Cluster,int)) +
  geom_boxplot(outliers = F,width = 0.5) +
  geom_jitter(shape = 21,size =2,width = 0.1) +
  facet_wrap(Gene_name ~.,scale = "free") +
  stat_compare_means(comparisons = list(c("Good-quality","Poor-quality_C1"),
                                        c("Good-quality","Poor-quality_C2"),
                                        c("Good-quality","Poor-quality_C3"))) +
  theme(axis.text.x = element_blank())





select <- c( "LAMA1","LAMB1","LAMC1")
df.tar <- df.q %>% 
  filter(Gene_name %in% select)


ggplot(df.tar,aes(Cluster,int,fill = Cluster)) +
  geom_boxplot(outliers = F,width = 0.5) +
  geom_jitter(shape = 21,size =2,width = 0.1) +
  facet_wrap(Gene_name ~.,scale = "free") +
  stat_compare_means(label = "p.signif",method = "wilcox.test",
                     comparisons = list(c("Good-quality","Poor-quality_C1"),
                                        c("Good-quality","Poor-quality_C2"),
                                        c("Good-quality","Poor-quality_C3"))) +
  
  scale_y_continuous(expand = expansion(mult = 0.1,0.2)) +
  ggsci::scale_fill_npg() +
  labs(x = "",y = "Relative intensity") +
  theme_bw() +
  theme(strip.background = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45,hjust =1),
        legend.position = "none")

ggsave("../result/5.inner-lineage/ligand_receptor/lamin.pdf",width = 6,height = 3)
ggsave("../result/5.inner-lineage/ligand_receptor/lamin.png",width = 6,height = 3)


  
