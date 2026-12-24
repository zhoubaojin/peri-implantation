library(tidyverse)
library(openxlsx)
library(RColorBrewer)
library(ggpubr)
library(ropls)
library(ggrepel)
library(ggVennDiagram)
library(Mfuzz)



# sample information
sample <- read.xlsx("../resource/sample.xlsx",sheet = "cluster")  
sample$category <- factor(sample$category,levels = unique(sample$category),ordered = T)
sample$class <- factor(sample$class,levels = unique(sample$class),ordered = T)


col.samplecategory <- brewer.pal(3, "Set2")
names(col.samplecategory) <- c("Morula","ICM-EPI","TE-EXE")

col.time <- brewer.pal(length(unique(sample$time)), "YlOrRd")
names(col.time) <- unique(sample$time)


col.sampleclass <- c("grey",brewer.pal(10, "Paired"))
names(col.sampleclass) <- c("Morula",sort(as.character(unique(sample$class)))[-11])
annotcol <- list(class = col.sampleclass,
                 category = col.samplecategory,
                 time = col.time)



# protein information
df.q <- read.xlsx("../result/intensity.xlsx",sheet = "zscore")
scale.sample <- df.q %>% gather(sample,int,-ID,-Gene)
scale.sample <- sample %>% left_join(scale.sample)
scale.sample$class <- factor(scale.sample$class,levels = unique(scale.sample$class),ordered = T)
scale.sample$int[scale.sample$int > 3] <- 3
scale.sample$int[scale.sample$int < -3] <- -3

# filter kruster test
df.stat <- df.q %>% 
  gather(sample,int,-ID,-Gene) %>% left_join(sample) %>% 
  group_by(ID) %>% 
  summarise(anova.pvalue = summary(aov(int ~ class))[[1]]$'Pr(>F)'[1],
            kruskal.test.pvalue = kruskal.test(int ~ class)$p.value  )



df.filter <- df.stat %>% filter(anova.pvalue < 0.05) 

df.mean <- df.filter %>% select(ID) %>% left_join(df.q) %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample   ) %>% 
  group_by(ID,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean)

scale.class <- df.mean %>% gather(class,int,-ID) 
scale.class <- data.frame(class = unique(sample$class)) %>% left_join(scale.class)
scale.class$class <- factor(scale.class$class,levels = unique(scale.class$class),ordered = T)



#-----  select cluster -----
load("../result/2.cluster.test/11.cluster")
sample.class <- sample %>% group_by(class,time,category) %>% summarise() %>% ungroup()
sample.class.0 <- sample.class %>% filter(category != "ICM-EPI") %>% 
  mutate(category  = "TE-EXE") %>% mutate(class = if_else(class == "Morula","Morula-1",class))
class <- sample.class %>% filter(category != "TE-EXE") %>% 
  mutate(category  = "ICM-EPI") %>% 
  bind_rows(sample.class.0)


new.c <- data.frame(cluster = c(1:11),
                    newcluster = c("09","06", "02","11","10","01","08","04","03","05","07"))


cluster.count <-data.frame(ID =  names(out.cluster$cluster),cluster =  out.cluster$cluster ) %>%
  group_by(cluster) %>% summarise(n =n()) %>% left_join(new.c) %>% 
  mutate(ccc = paste0(cluster = paste0("C",newcluster,"\nn=",n,""))) %>% arrange(newcluster)
cluster.count$ccc <- factor(cluster.count$ccc,levels = unique(cluster.count$ccc),ordered = T)

cluster.membership <- out.cluster$membership %>% as.data.frame() %>% 
  bind_cols(data.frame(ID = row.names(out.cluster$membership))) %>% 
  gather(class,m,-ID)  %>% 
  group_by(ID) %>% summarise(membership = max(m))



cluster.zcore <- cluster.count %>% 
  left_join(data.frame(ID =  names(out.cluster$cluster),cluster =  out.cluster$cluster ) ) %>% 
  left_join(scale.class,by = "ID") %>% 
  left_join(cluster.membership,by = "ID") %>% 
  arrange(ccc,membership)

cluster.center <- cluster.count %>% arrange(cluster) %>% 
  bind_cols(out.cluster$centers) %>% 
  gather(class,int,sample$class) %>% 
  mutate(ID = "center") %>% 
  arrange(ccc)

p.cluster <- cluster.zcore %>% 
  filter(class == "Morula") %>% 
  mutate(class = "Morula-1") %>% 
  bind_rows(cluster.zcore) %>% 
  left_join(class) %>% arrange(category,time)

p.cluster.c <- cluster.center %>% 
  filter(class == "Morula") %>% 
  mutate(class = "Morula-1") %>% 
  bind_rows(cluster.center) %>% 
  left_join(class)%>% arrange(category,time)

p.cluster$class <- factor(p.cluster$class,levels = unique(p.cluster$class),ordered = T)     
p.cluster.c$ccc <- factor(p.cluster.c$ccc,levels = unique(p.cluster.c$ccc),ordered = T)     


df.lab <- cluster.zcore %>% group_by(ccc) %>% summarise() %>% mutate(category = "ICM-EPI")
p <- ggplot(p.cluster) +
  #  annotate(geom = "rect",ymin = -Inf,ymax = Inf,xmin = 5.5,xmax = 6.5,fill = "#66C2A5",alpha = 0.5) +
  #  annotate(geom = "rect",ymin = -Inf,ymax = Inf,xmin = -Inf,xmax = 5.5,fill = "#FC8D62",alpha = 0.5) +
  #  annotate(geom = "rect",ymin = -Inf,ymax = Inf,xmin = 6.5,xmax = Inf,fill = "#8DA0CB",alpha = 0.5) +
  
  geom_line(aes(time,int,col = membership,group = ID),alpha = 0.1) +
  geom_line(data=p.cluster.c,aes(time,int,group = ID),linewidth  = 1,linetype = 1,col = "red4") +
  #geom_label(data = df.lab,aes(label = ccc,x= 2.5,y = 3),vjust = 1,size = 3,hjust = 0) +
  scale_color_gradient(low = "yellow",high = "red")+
  scale_y_continuous(n.breaks = 4) +
  scale_x_continuous(expand = expansion(mult = c(0,0)),n.breaks = 3) +
  labs(y = "Z-score",col = "Membership",x = "Time (d)") +
  facet_grid(ccc ~ category,scale = "free",space = "free_x") +
  theme_bw() +
  theme(legend.position = "bottom",
        strip.text.y =  element_text(angle = 90), 
        
        axis.line =element_line(),
        panel.grid = element_blank()
        
  )



library(grid)

g <- ggplot_gtable(ggplot_build(p))
strip_both <- which(grepl('strip-', g$layout$name))



fills <- c("#FC8D62","#8DA0CB",colorRampPalette(brewer.pal(9,"Spectral"))(11))

k <- 1

for (i in strip_both) {
  j <- which(grepl('rect', g$grobs[[i]]$grobs[[1]]$childrenOrder))
  g$grobs[[i]]$grobs[[1]]$children[[j]]$gp$fill <- fills[k]
  k <- k+1
}
grid.draw(g)

ggsave(g,file = "../result/2.cluster/cluster.line2.png",width = 3,height = 9)
ggsave(g,file = "../result/2.cluster/cluster.line2.pdf",width = 3,height = 9)







#----- function analysis of each cluster ------
wb<- createWorkbook()
load("../resource//mouse.uniprot.function.rda")
df.id  <- fun$protein

to.fun <-  cluster.zcore %>% 
  mutate(Cluster = newcluster,ClusterCount = ccc ) %>% 
  left_join(df.stat) %>% 
  select(Cluster,ClusterCount,ID,anova.pvalue,kruskal.test.pvalue,membership,class,int) %>% 
  spread(class,int) %>% 
  left_join(df.id,by  = c("ID"="protein"))

addWorksheet(wb,"cluster")
writeData(wb,"cluster",to.fun)


cluster.num <- to.fun %>% group_by(Cluster) %>% summarise(num.cluster = n())

# go

df.term <- to.fun %>% 
  mutate(term = go_biologicalprocess) %>%
  separate_rows(term,sep =";") %>%
  filter(!is.na(term)) %>%
  group_by(Cluster,term) %>% summarise(num.target=n(),gene = paste0(genename,collapse = ";"))  %>%
  separate(term,into = c("termid","term"),sep = "::") %>% select(-termid) %>%
  left_join(fun$term$go,by = "term" ) %>% mutate(num.term = bgcount)



num.all <- fun$bgnum %>% filter(database == "go") %>% select(bg) %>% as.numeric()

fun.pvalue.go <- df.term %>% 
  left_join(cluster.num) %>% 
  group_by(Cluster,termid,term,gene,num.target,num.term,num.cluster) %>% 
  summarise(pvalue = phyper(num.target-1,num.term,num.all - num.term,num.cluster,lower.tail = F,log.p = F )) %>% 
  mutate(qvalue = p.adjust(pvalue,method = "BH",n = num.cluster)) %>% ungroup()

addWorksheet(wb,"go_biologicalprocess")
writeData(wb,"go_biologicalprocess",fun.pvalue.go)


# kegg
df.term <- to.fun %>% 
  mutate(term = kegg_pathway) %>%
  separate_rows(term,sep =";") %>%
  filter(!is.na(term)) %>% 
  mutate(col = paste0(ko,"+red")) %>% 
  group_by(Cluster,term) %>% summarise(num.target=n(),gene = paste0(genename,collapse = ";"),col = paste(col,collapse = "%0D%0A"))%>%
  separate(term,into = c("l1","l2","l3"),sep = "\\|\\|") %>% 
  separate(l3,into = c("termid","term"),sep = "::") %>% select(-termid) %>%
  left_join(fun$term$kegg_pathway,by = "term" ) %>% mutate(num.term = bgcount)


num.all <- fun$bgnum %>% filter(database == "kegg") %>% select(bg) %>% as.numeric()


fun.pvalue.kegg <- df.term %>% 
  left_join(cluster.num) %>% 
  group_by(Cluster,level1,level2,termid,term,gene,num.target,num.term,num.cluster,col) %>% 
  summarise(pvalue = phyper(num.target-1,num.term,num.all - num.term,num.cluster,lower.tail = F,log.p = F )) %>% 
  mutate(qvalue = p.adjust(pvalue,method = "BH",n = num.cluster)) %>% ungroup() %>% 
  mutate(link = paste0("https://www.kegg.jp/kegg-bin/show_pathway?map=map",termid,"&multi_query=",col)) %>% select(-col)

class(fun.pvalue.kegg$link) <- "hyperlink"
addWorksheet(wb,"kegg_pathway")
writeData(wb,"kegg_pathway",fun.pvalue.kegg)

# reactome

df.term <- to.fun %>% 
  mutate(term = reactome_pathways) %>%
  separate_rows(term,sep =";") %>%
  filter(!is.na(term)) %>%
  group_by(Cluster,term) %>% summarise(num.target=n(),gene = paste0(genename,collapse = ";"))  %>%
  separate(term,into = c("category","t"),sep = "\\|\\|") %>% 
  separate(t,into = c("termid","term"),sep = "::") %>%
  group_by(Cluster,termid,gene,num.target) %>% summarise() %>% ungroup() %>% 
  inner_join(fun$term$reacome,by = "termid" ) %>% mutate(num.term = bgcount) %>% 
  group_by(Cluster,termid) %>% top_n(n = 1,wt = category) %>% ungroup()


num.all <- fun$bgnum %>% filter(database == "reactome") %>% select(bg) %>% as.numeric()

fun.pvalue.reat <- df.term %>% 
  left_join(cluster.num) %>% 
  group_by(Cluster,category,termid,term,gene,num.target,num.term,num.cluster) %>% 
  summarise(pvalue = phyper(num.target,num.term,num.all - num.term,num.cluster,lower.tail = F,log.p = F )) %>% 
  mutate(qvalue = p.adjust(pvalue,method = "BH",n = num.cluster)) %>% 
  ungroup()
addWorksheet(wb,"reactome_pathway")
writeData(wb,"reactome_pathway",fun.pvalue.reat)







saveWorkbook(wb,file = "../result/2.cluster//cluster.xlsx",overwrite = T)







#-----
#
# overview of kegg
#
#-----
load("../resource/mouse.uniprot.function.rda")
df.kegg <- openxlsx::read.xlsx("../result/2.cluster/cluster.xlsx",sheet = "kegg_pathway")
df.kegg.level <- fun$term$kegg_pathway %>% 
  select(termid,level1id,level2id)




# dotplot
kegg.num <- df.kegg %>%  
  filter(pvalue < 0.05) %>% 
  select(term,Cluster,num.target) 

kegg.heat <- df.kegg %>% mutate(log = -log10(pvalue)) %>% 
  filter(level1 != "Human Diseases") %>% 
#  filter(pvalue < 0.05) %>% 
  filter(pvalue <0.01 | 
           term == "AMPK signaling pathway" |
           term == "Longevity regulating pathway") %>%  
  #  mutate(cluster = str_replace(paste0("C",cluster +100),"C1","C"))  %>% 
  select(level1,level2,termid,term,log,Cluster) %>% 
  spread(Cluster,log)  %>% 
  gather(Cluster,log,`01`:`11`) %>% left_join(kegg.num,by = c("term","Cluster")) %>% 
  left_join(df.kegg.level) %>% 
  filter(log > 0)%>% 
  #arrange(desc(level2id),desc(termid)) %>% 
  arrange(desc(level1id),Cluster,desc(level2id)) %>% 
  mutate(log = if_else(log > 10,10,log))



select.p <- kegg.heat %>% 
  filter(term != "Ascorbate and aldarate metabolism" &
           term != "Valine, leucine and isoleucine degradation" &
           term != "Tryptophan metabolism" &
           term != "beta-Alanine metabolism" &
           term != "Various types of N-glycan biosynthesis" &
           term != "Vitamin B6 metabolism" &
           term != "Terpenoid backbone biosynthesis" &
           term != "Butanoate metabolism" &
           term != "Propanoate metabolism" &
           term != "Fatty acid biosynthesis" &
           term != "Fatty acid elongation" &
           term != "Glycosphingolipid biosynthesis - ganglio series" &
           term != "Glycosphingolipid biosynthesis - globo and isoglobo series" &
           term != "Glycosylphosphatidylinositol (GPI)-anchor biosynthesis" &
           
           term != "Arginine and proline metabolism" &
           term != "Glycerolipid metabolism" &
           term != "Glycosaminoglycan degradation" &
           
           
           term != "RNA degradation" &
           term != "mRNA surveillance pathway" &
           term != "Proteasome" &
           term != "Basal transcription factors" &
           term != "Base excision repair" &
           term != "Non-homologous end-joining" &
           term != "Homologous recombination" &
           term != "Sulfur relay system" &
           term != "Ribosome biogenesis in eukaryotes" &
           term != "Protein export" &
           term != "Autophagy - other" &
           term != "Oocyte meiosis" &
           
           term != "Gap junction" &
           
           
           term != "Longevity regulating pathway - multiple species" &
           term != "T cell receptor signaling pathway" &
           term != "Fc epsilon RI signaling pathway" &
           term != "Cardiac muscle contraction" &
           term != "Thyroid hormone synthesis" &
           term != "Progesterone-mediated oocyte maturation" &
           term != "Synaptic vesicle cycle" &
           term != "Vasopressin-regulated water reabsorption" &
           term != "Cytosolic DNA-sensing pathway" &
           term != "Neurotrophin signaling pathway"
  ) 



to.p <- data.frame(term = rev(unique(select.p$term))) %>% 
  left_join(select.p) %>% 
  mutate(term = str_replace(term," - animal","")) %>% 
  mutate(level1 = str_replace(level1,"Environmental Information Processing","Env. Inf.\nPro."))

to.p$level1 <- factor(to.p$level1,levels = unique(to.p$level1),ordered = T)
to.p$term <- factor(to.p$term,levels = unique(to.p$term),ordered = T)
ggplot(to.p) +
  geom_point(aes(Cluster,term,fill = log,size = num.target),col = "black",alpha = 0.5,shape = 21) +
 # annotate(geom = "rect",xmin = -Inf,xmax = 5.5,ymin = -Inf,ymax = Inf,fill = "steelblue2",alpha = 0.2) +
#  annotate(geom = "rect",xmin = 5.5,xmax = 7.5,ymin = -Inf,ymax = Inf,fill = col.samplecategory[2],alpha = 0.2) +
#  annotate(geom = "rect",xmin = 7.5,xmax = Inf,ymin = -Inf,ymax = Inf,fill = col.samplecategory[3],alpha = 0.2) +
  
 # geom_vline(xintercept = 5.5,lty = 2,col = "grey") +
  facet_grid(level1 ~.,scale = "free_y",space = "free_y",switch = "y") +
  scale_y_discrete(position = "right") +
  #scale_size_continuous(range = c(1,6),limits = c(3,60))+
  theme_bw() +
  labs(x = "Cluster", size = "Protein count",
       fill = expression(-log[10]*italic(P)*val))+
  scale_fill_distiller(palette = "Spectral",direction = -1) +
  theme(legend.position = "bottom",legend.box  = "vertical",
        axis.title.y = element_blank(),strip.background  = element_blank())

ggsave("../result/2.cluster/cluster.kegg.png",width = 6,height = 9)
ggsave("../result/2.cluster/cluster.kegg.pdf",width = 6,height = 9)










# heatmap
kegg.heat <- df.kegg %>% mutate(log = -log10(pvalue)) %>% 
  filter(pvalue <0.05) %>% 
  select(level1,level2,termid,term,log,Cluster) %>% 
  spread(Cluster,log) 


to.heat <- fun$term$kegg_pathway %>% arrange(level1id,level2id) %>% ungroup() %>% 
  select(termid) %>% left_join(kegg.heat) %>%filter(!is.na(level1)) %>% 
  filter(level1 != "Human Diseases")

to.heat$level1 <- factor(to.heat$level1,levels = unique(to.heat$level1),ordered = T)
to.heat$level2 <- factor(to.heat$level2,levels = unique(to.heat$level2),ordered = T)

gap <- to.heat %>% group_by(level1) %>% summarise(n = n()) %>% mutate(sum = cumsum(n))
annot.path <- to.heat %>% select(level1,level2) %>% as.data.frame()
row.names(annot.path) <- to.heat$term

heat <- to.heat %>% select(-level1,-level2,-term,-termid) %>% as.matrix()
row.names(heat) <- to.heat$term
heat[is.na(heat)] <-0
heat[heat >10] <- 10

heatcol <- colorRampPalette(brewer.pal(6,"Paired"))(100)
col.level1 <- brewer.pal(length(unique(to.heat$level1)),"Set1")
names(col.level1) <- unique(to.heat$level1)
col.level2 <- colorRampPalette(brewer.pal(8,"Set2"))(length(unique(to.heat$level2)))
names(col.level2) <- unique(to.heat$level2)

col.annol <- list(level1 = col.level1,
                  level2 = col.level2)
p <- pheatmap::pheatmap(heat,cluster_rows = F,cluster_cols = F,color = heatcol,
                        annotation_colors = col.annol,
                        annotation_row = annot.path,
                        gaps_row = gap$sum)
pp <-ggplotify::as.ggplot(p)
ggsave(pp,file = "../result/2.cluster/cluster.pathway.overview.png",width = 10,height = 10)





for(path.c in unique(to.heat$level1) ){
  message(path.c)
  to.heat.i <- to.heat %>% filter(level1 == path.c)
  
  
  annot.path <- to.heat.i %>% select(level2) %>% as.data.frame()
  row.names(annot.path) <- to.heat.i$term
  
  heat <- to.heat.i %>% select(-level1,-level2,-term,-termid) %>% as.matrix()
  row.names(heat) <- to.heat.i$term
  heat[is.na(heat)] <-0
  heat[heat >10] <- 10
  
  heatcol <- colorRampPalette(brewer.pal(6,"Paired"))(100)
  names(col.level1) <- unique(to.heat.i$level1)
  col.level2 <- colorRampPalette(brewer.pal(8,"Set2"))(length(unique(to.heat.i$level2)))
  names(col.level2) <- unique(to.heat.i$level2)
  
  col.annol <- list(level2 = col.level2)
  p <- pheatmap::pheatmap(heat,cluster_rows = F,cluster_cols = F,
                          annotation_names_row = F,
                          annotation_colors = col.annol,
                          annotation_row = annot.path)
  pp <-ggplotify::as.ggplot(p)
  
  ggsave(pp,file = paste0("../result/2.cluster/cluster.pathway.",path.c,".png"),
         width = 10,height = 2+ nrow(heat) *0.1)
  
}



