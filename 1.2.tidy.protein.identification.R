library(tidyverse)
library(openxlsx)
library(RColorBrewer)
library(ggpubr)
library(scatterpie)


load("../resource//mouse.uniprot.function.rda")

sample <- read.xlsx("../resource/sample.xlsx") %>% 
  arrange(time) 
sample$class <- factor(sample$class,levels = unique(sample$class),ordered = T)
col.samplecategory <- brewer.pal(4, "Set2")
names(col.samplecategory) <- unique(sample$category)

col.time <- brewer.pal(length(unique(sample$time)), "YlOrRd")
names(col.time) <- unique(sample$time)

col.sampleclass <- c("grey",brewer.pal(10, "Paired"),"wheat")
names(col.sampleclass) <- c(unique(sample$class))
annotcol <- list(class = col.sampleclass,
                 category = col.samplecategory,
                 time = col.time)




file.1 <- read_delim("../search_embryo/rt//report.pg_matrix.tsv") %>% 
  mutate(cont = str_match(Protein.Group,"cRAP-")) %>% 
  filter(is.na(cont)) %>% 
  mutate(ID =str_replace(Protein.Group,";.+","")) %>% 
  mutate(PeptideCount = N.Sequences) %>% 
  select(ID,PeptideCount,contains("raw"))


file.2 <- read_delim("../search_mESC/rt/report.pg_matrix.tsv") %>% 
  mutate(cont = str_match(Protein.Group,"cRAP-")) %>% 
  filter(is.na(cont)) %>% 
  mutate(ID =str_replace(Protein.Group,";.+","")) %>% 
  mutate(PeptideCount = N.Sequences) %>% 
  select(ID,PeptideCount,contains("raw"))


ggVennDiagram::ggVennDiagram(list(qc = file.2$ID,
                                  sample = file.1$ID))




# combine 2 set
# mESC data search with C modification
# embryo cells search without C modification

df.q.t <- file.1 %>% 
  full_join(file.2,by = "ID") %>% 
  select(ID,sample$file) %>% 
  gather(file,int,-ID) %>% 
  left_join(sample) %>% 
  filter(int >0)


df.id.qc <- 
  file.1 %>% 
  full_join(file.2,by = "ID") %>% 
  select(ID,contains("PeptideCount")) %>% 
  gather(p,n,-ID) %>% 
  filter(n>0) %>% 
  group_by(ID) %>% summarise(PeptideCount =max(n)) %>% ungroup() 




df.count <- df.q.t %>%
  group_by(category,time,class,sample,order) %>% summarise(n =n()) %>% arrange(order)
df.count$sample <- factor(df.count$sample,levels = unique(df.count$sample),ordered = T)
df.count$category <- factor(df.count$category,levels = unique(df.count$category),ordered = T)
ggplot(df.count,aes(sample,n)) +
  geom_bar(aes(fill = class),stat = "identity") +
  scale_fill_manual(values = col.sampleclass) +
  scale_y_continuous(expand = expansion(mult = c(0,0.1))) +
  labs(y = "No. protein groups",x = "Injection")  +
  theme_classic() +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())







#--------
# count embryo protein
#--------


df <- df.q.t #%>%   filter(category != "QC" ) 
count.pro <- df %>% 
  group_by(ID) %>% summarise(sn=n()) %>% mutate(per = sn/length(unique(df$sample)))

count.pro.q.1 <- count.pro %>% filter(per >0)
count.pro.q.25 <- count.pro %>% filter(per >=0.25)
count.pro.q.50 <- count.pro %>% filter(per >=0.50)
count.pro.q.100 <- count.pro %>% filter(per ==1)


ggplot(count.pro) +
  annotate(geom = "text",size = 3,x= 0  , y=nrow(count.pro),hjust = 0,vjust = -0.2,
           label = paste0(scales::comma(nrow(count.pro)), " identified proteins")) +
  
  annotate(geom = "rect",xmin = 0.25,xmax = 1,ymin = 0,ymax = nrow(count.pro.q.25),fill = "green4",alpha =0.2 )+
  annotate(geom = "text",size = 3,x= 0.25  , y=nrow(count.pro.q.25),hjust = 0,vjust = 0,
           label = paste0(scales::comma(nrow(count.pro.q.25)), " proteins in more than 25% samples"),col = "green4") +
  
  
  annotate(geom = "rect",xmin = 0.5,xmax = 1,ymin = 0,ymax = nrow(count.pro.q.50),fill = "red",alpha =0.2 )+
  annotate(geom = "text",size = 3,x= 0.5, y=nrow(count.pro.q.50),hjust = 0,vjust = 1,
           label = paste0(scales::comma(nrow(count.pro.q.50)), " proteins in more than 50% samples"),col = "red4") +
  
  annotate(geom = "text",size = 3,x= 1, y=nrow(count.pro.q.100),hjust = 1,vjust = -0.5,
           label = paste0(scales::comma(nrow(count.pro.q.100)), " proteins in all samples"),col = "black") +
  
  geom_histogram(aes(per),bins = 100,col = "black",fill = "steelblue") +
  
  
  theme_classic() +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::comma,limits = c(0,nrow(count.pro)*1.1)) +
  geom_hline(yintercept = nrow(count.pro),lty = 3) +
  geom_hline(yintercept = nrow(count.pro.q.100),lty = 3,col="black") +
   
  labs(x = "Proportion of quantified proteins in embryo samples",y = "Protein count")



#ggsave("../result/1.global/1.id.count.noqc.pdf",width =6,height = 4)  
#ggsave("../result/1.global/1.id.count.noqc.png",width =6,height = 4)  


# count peptdie count
method.missing <- 0.25

df.count <-  count.pro %>% filter(per > method.missing) %>% 
  left_join(df.id.qc) %>% 
  mutate(count = if_else(PeptideCount == 1,"1",
                         if_else(PeptideCount == 2,"2",
                                 if_else(PeptideCount == 3,"3",
                                         if_else(PeptideCount == 4,"4","5 more")
                                 )
                         )
  )) %>% group_by(count) %>% summarise(n=n()) %>% mutate(per = n/7100)


ggplot(df.count,aes(count,n)) +
  geom_bar(stat = "identity",width = 0.7,fill = "steelblue") +
  scale_y_continuous(expand = expansion(mult = c(0,0.3)),labels = scales::comma) +
  geom_text(aes(label = scales::percent(per,accuracy = 0.1)),angle = 90,hjust = -0.2,size = 3) +
  labs(x = "Unique peptide count",y = "Protein count") +
  theme_classic()


#ggsave("../result/1.global/1.id.count.25.peptides.pdf",width =4,height = 4)  
#ggsave("../result/1.global/1.id.count.25.peptides.png",width =4,height = 4)  






#-----------------
# 1. count identification
#-----------------

df.count <- df.q.t %>%
  group_by(category,time,class,sample,order) %>% summarise(n =n()) %>% arrange(order) %>% 
  mutate(type = if_else(category == "QC","QC","Embryo cell"))

df.count$sample <- factor(df.count$sample,levels = unique(df.count$sample),ordered = T)

ggplot(df.count,aes(sample,n)) +
  geom_bar(aes(fill = type),stat = "identity") +
  geom_hline(yintercept = length(unique(df.q.t$ID)),lty = 3) +
  annotate(geom = "text",y = length(unique(df.q.t$ID)),x = "mESC-10ul-2",vjust = 1.2,
           label = paste0(scales::comma(length(unique(df.q.t$ID)))," identified PGs"),size = 3) +
  
  geom_hline(yintercept = mean(df.count$n),lty = 3) +
  annotate(geom = "text",y = mean(df.count$n),x = "mESC-10ul-3",label = paste0("Average: ",scales::comma(mean(df.count$n))," PGs"),size = 3,vjust = -1 ) +
  
  scale_fill_manual(values = c("grey","steelblue4")) +
  scale_y_continuous(expand = expansion(mult = c(0,0)),labels = scales::comma) +
  labs(y = "No. protein groups",x = "MS Injection",fill = "")  +
  theme_classic() +
  theme(legend.position = c(0.5,0.9),
        legend.background = element_blank(),legend.direction = "horizontal",
        panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

#ggsave("../result/1.global/1.id.bar.png",width = 4,height = 4)
#ggsave("../result/1.global/1.id.bar.pdf",width = 4,height = 4)


df.count.m <- df.count %>% group_by(class) %>% summarise(mean = mean(n),sd = sd(n))
ggplot(df.count,aes(class,n,fill = class)) +
  geom_bar(data = df.count.m,aes(class,mean),stat = "identity",col = "black") +
  geom_errorbar(data = df.count.m,aes(ymin = mean-sd,ymax = mean+sd,y = mean),width = 0.2) +
  geom_jitter(shape = 21,width = 0.2) +
  #ggpubr::stat_compare_means() +
  scale_fill_manual(values = col.sampleclass) +
  scale_y_continuous(labels = scales::comma) +
  labs(x = "", fill = "",y = "No. protein groups") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 60,hjust = 1),
        legend.position = "none")


#ggsave("../result/1.global/1.id.bar.class.png",width = 5,height = 4)
#ggsave("../result/1.global/1.id.bar.class.png",width = 5,height = 4)


# cell type class
list.cell <-  df.q.t %>%
  filter(class != "mESC") %>% 
  filter(int >0) %>% 
  group_by(ID,class) %>% summarise(mean = mean(int) )%>% ungroup() %>% 
  mutate(is = 1) %>% select(ID,class,is) %>% spread(class,is) %>% 
  as.data.frame()

list.cell[,-1][is.na(list.cell[,-1])] <- 0

library(UpSetR)


png("../result/1.global/1.id.overlap.png",res = 300,units = "cm",height =12,width = 15)
upset(  list.cell,  point.size = 5,
        sets = rev(as.character(unique(sample$class)))[-1],
        keep.order = T,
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
        sets.bar.color = rev(col.sampleclass)[-1],
        matrix.color = "#FB9A99", 
        main.bar.color = "#1f77b4", 
        shade.color = "#d0e5f5",  
        shade.alpha = 0.5  
)
dev.off()



#-----------------------
#
# top rank
#
#-----------------------


file.tf <- read_delim("../result/0.processing/final.tf.txt")


df.mean <- df.q.t %>% 
 # filter(class != "mESC") %>% 
  mutate(log = log10(int)) %>% 
  group_by(ID) %>% summarise(mean = mean(log),sd =sd(log)) %>%
  left_join(fun$protein,by = c("ID" = "protein") ) %>% 
  filter(ID != "iRT") %>%
  arrange(desc(mean))
df.mean$rank <- 1:nrow(df.mean) 

df.tf <- df.mean %>% filter(ID %in% file.tf$ID) 
df.tf <- df.tf %>% mutate(type = paste0(nrow(df.tf), " transcrition factors"))

df.label <- df.tf %>% 
  filter(genename == "Sox2" |
           genename == "Sox3" |
           genename == "Pou5f1" |
           genename == "Nanog" |
           genename == "Cdx2" |
           genename == "Stat3" |
           genename == "Hic2" |
           genename == "Gata3" |
           genename == "Tead4" |
           genename == "JunB" |
           genename == "Tead3" |
           genename == "Stat2" |
           genename == "Tfam" |
           genename == "Ubtf" |
           genename == "Tfeb" |
           genename == "Arid3c"
  ) %>% group_by(genename) %>% top_n(n = 1,wt = mean)

#p<-
ggplot(df.mean,aes(rank,mean)) +
  geom_errorbar(aes(ymax = mean+sd,ymin = mean-sd),linewidth = 0.1,col = "grey",alpha = 0.1) +
  geom_point(alpha = 0.5,size= 0.5,col = "grey") +
  geom_point(data =df.tf,aes(rank,mean,col = type),size = 1,alpha = 0.5) +
  ggrepel::geom_text_repel(data =df.label,aes(rank,mean,label = genename),
                  size = 3,
                  min.segment.length = 0, 
                  seed = 42, 
                  box.padding = 0.5,
                  max.overlaps = Inf,
                  arrow = arrow(length = unit(0.010, "npc")),
                  nudge_x = .15,
                  nudge_y = .5
  ) +
  labs(x = "Rank proteins",y = expression(log[10]*'(Mean intenisty)'),col = "") +
  guides(color = guide_legend(override.aes = list(alpha = 1))) +
  scale_x_continuous(labels = scales::comma) +
  theme_classic()  +
  theme(legend.position = c(0.7,0.85))

ggsave(file = "../result/1.global/1.id.rank.tf.png",width = 4,height = 4 ) 
ggsave(file = "../result/1.global/1.id.rank.tf.pdf",width = 4,height = 4 ) 








#-----------------------
# PCA QC
#-----------------------


method.missing <- 0.25
df.count <-  count.pro %>% filter(per > method.missing) %>% 
  left_join(df.id.qc) %>% 
  mutate(count = if_else(Peptide.Count == 1,"1",
                         if_else(Peptide.Count == 2,"2",
                                 if_else(Peptide.Count == 3,"3",
                                         if_else(Peptide.Count == 4,"4","5 more")
                                 )
                         )
  )) %>% group_by(count) %>% summarise(n=n()) %>% mutate(per = n/7100)


ggplot(df.count,aes(count,n)) +
  geom_bar(stat = "identity",width = 0.7) +
  scale_y_continuous(expand = expansion(mult = c(0,0.3)),labels = scales::comma) +
  geom_text(aes(label = scales::percent(per,accuracy = 0.1)),angle = 90,hjust = -0.2,size = 3) +
  labs(x = "Unique peptide count",y = "Protein count") +
  theme_classic()

#ggsave("../result/1.global/1.id.count.peptide.png",width = 2.5,height = 2.5)

to.impute <- count.pro %>% filter(per > method.missing) %>% select(ID) %>% 
  left_join(df.q.t) %>%  select(ID,sample,int) %>% spread(ID,int)

for(i in 2:ncol(to.impute)){
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
  
}

df.log <- to.impute %>% gather(ID,int,-sample) %>% mutate(log = log10(int)) %>% 
  select(sample,log,ID) %>% spread(ID,log)

to.pca <- df.log %>% select(-sample) %>% as.data.frame()
rownames(to.pca) <- df.log$sample



library(ropls)
pca <- opls(to.pca,crossvalI = nrow(to.pca),predI = 3)

r2x <- pca@summaryDF[, "R2X(cum)"]
scorex <- round(pca@modelDF$R2X[1]*100,2)
scorey <- round(pca@modelDF$R2X[2]*100,2)
df.score <- data.frame(sample = rownames(pca@scoreMN),
                       p1 = pca@scoreMN[,"p1"],
                       p2 = pca@scoreMN[,"p2"]) %>% 
  left_join(sample,by = "sample")
p1  <-
  ggplot(df.score,aes(p1,p2)) +
  stat_ellipse(aes(col = class,fill = class),geom = "polygon",level = 0.95,alpha = 0.2)+
#  geom_text(aes(col = class,label = sample)) +
  scale_color_manual(values = col.sampleclass)+
  scale_fill_manual(values = col.sampleclass) +
  geom_hline(yintercept = 0, colour = "gray",lty = 3) +
  geom_vline(xintercept = 0, colour = "gray",lty = 3) +
  geom_point(aes(col = class,fill = class)) +
  labs(x = paste0("PC1(",scorex,"%)"),y = paste0("PC2(",scorey,"%)"),col = "",fill = "") +
  theme_classic() +
  theme(
    legend.position = "right")



p1  
ggsave("../result/1.global/1.q.pca.png",width = 5,height = 4)
ggsave("../result/1.global/1.q.pca.pdf",width = 5,height = 4)












#---- 
# out
#----
file.pep <- read_delim("../search_mESC//rt/report.pr_matrix.tsv") 
df.pep.qc <- file.pep %>% 
  mutate(ID = Protein.Ids) %>% 
  separate_rows(ID,sep = ";") %>% 
  group_by(ID,Stripped.Sequence) %>% summarise() %>% ungroup() %>% 
  group_by(ID) %>%  summarise(Peptide.Count = n(),Peptide = paste(Stripped.Sequence,collapse = ";"))
df.pre.qc <- file.pep %>% 
  mutate(ID = Protein.Ids) %>% 
  separate_rows(ID,sep = ";") %>% 
  group_by(ID,Precursor.Id) %>% summarise() %>% ungroup() %>% 
  group_by(ID) %>%  summarise(Precursor.Count = n(),Precursor = paste(Precursor.Id,collapse = ";"))


file.pep <- read_delim("../search_embryo//rt/report.pr_matrix.tsv") 
df.pep <- file.pep %>% 
  mutate(ID = Protein.Ids) %>% 
  separate_rows(ID,sep = ";") %>% 
  group_by(ID,Stripped.Sequence) %>% summarise() %>% ungroup() %>% 
  group_by(ID) %>%  summarise(Peptide.Count = n(),Peptide = paste(Stripped.Sequence,collapse = ";"))
df.pre <- file.pep %>% 
  mutate(ID = Protein.Ids) %>% 
  separate_rows(ID,sep = ";") %>% 
  group_by(ID,Precursor.Id) %>% summarise() %>% ungroup() %>% 
  group_by(ID) %>%  summarise(Precursor.Count = n(),Precursor = paste(Precursor.Id,collapse = ";"))

df.id.qc.0 <- 
  df.q.t %>% 
  filter(class != "mESC") %>% 
  select(sample,int,ID) %>% spread(sample,int) %>% 
  select(ID) %>% left_join(df.pep) %>% left_join(df.pre)


df.id.qc <- data.frame(ID = unique(df.q.t$ID)) %>% 
  anti_join(df.id.qc.0) %>% 
  left_join(df.pep.qc) %>% left_join(df.pre.qc) %>% 
  bind_rows(df.id.qc.0)

df.name <- fun$protein %>% mutate(ID = protein,Gene =genename) %>% select(ID,Gene)


out <-df.name %>% right_join( df.q.t) %>% 
  left_join(df.id.qc) %>% 
  select(ID,Gene,Peptide.Count,Peptide,Precursor.Count,Precursor,sample,int ) %>% 
  spread(sample,int) %>% 
  arrange(desc(Peptide.Count),Gene)


write.table(x=out,file = "Int.xls",row.names = F,quote = F,sep = "\t")
wb<- createWorkbook()
addWorksheet(wb,"raw")
writeData(wb,"raw",out)
# saveWorkbook(wb,"../result/1.global/intensity.xlsx")
