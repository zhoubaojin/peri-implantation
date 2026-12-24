library(tidyverse)
library(openxlsx)
library(RColorBrewer)
library(ggpubr)
library(ropls)
library(ggrepel)
library(ggVennDiagram)
library(Mfuzz)
library(patchwork)

# sample information
sample <- read.xlsx("../resource//sample.xlsx",sheet = "cluster")  
#sample$category <- factor(sample$category,levels = unique(sample$category),ordered = T)
#sample$class <- factor(sample$class,levels = unique(sample$class),ordered = T)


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


ggplot(df.stat,aes(-log10(anova.pvalue),-log10(kruskal.test.pvalue)) ) +
  geom_point()


df.stat %>% filter(anova.pvalue <0.05) %>% nrow()
df.stat %>% filter(kruskal.test.pvalue <0.05) %>% nrow()



df.filter <- df.stat %>% filter(anova.pvalue < 0.05) 



df.mean <- df.filter %>% select(ID) %>% left_join(df.q) %>% 
  gather(sample,int,-ID,-Gene) %>% 
  left_join(sample) %>% 
  group_by(ID,class) %>% summarise(mean = mean(int)) %>% ungroup() %>% 
  spread(class,mean) %>% 
  relocate(Morula,.after = "ID")

scale.class <- df.mean %>% gather(class,int,-ID)
write.table(x = df.mean,file = "../result/2.cluster.test/to.fuzzy.xls",row.names = F,sep = "\t")


e <- table2eset("../result/2.cluster.test/to.fuzzy.xls")



for(i in c(10:20)) {
  para.cluster = i
  para.m <- mestimate(e)
  para.membership <- 0.25
  
  out.cluster <- mfuzz(e,c=para.cluster,m=para.m) #m = fuzzification parameter
  save(out.cluster,file = paste0("../result/2.cluster.test/",i,".cluster"))
  
  
  
  # cluster information
  
  
  cluster.count <-data.frame(ID =  names(out.cluster$cluster),cluster =  out.cluster$cluster ) %>%
    group_by(cluster) %>% summarise(n =n()) %>% 
    mutate(ccc = paste0(cluster = paste0(cluster,"(n=",n,")")))
  cluster.count$ccc <- factor(cluster.count$ccc,levels = unique(cluster.count$ccc),ordered = T)
  
  cluster.membership <- out.cluster$membership %>% as.data.frame() %>% 
    bind_cols(data.frame(ID = row.names(out.cluster$membership))) %>% 
    gather(class,m,-ID)  %>% 
    group_by(ID) %>% summarise(membership = max(m))
  
  
  
  cluster.zcore <- cluster.count %>% 
    left_join(data.frame(ID =  names(out.cluster$cluster),cluster =  out.cluster$cluster ) ) %>% 
    left_join(scale.class,by = "ID") %>% 
    left_join(cluster.membership,by = "ID")
  cluster.zcore$ccc <- factor(cluster.zcore$ccc,levels = unique(cluster.zcore$ccc),ordered = T)     
  
  cluster.center <- cluster.count %>% 
    bind_cols(out.cluster$centers) %>% 
    gather(class,int,sample$class) %>% 
    mutate(ID = "center")
  cluster.center$ccc <- factor(cluster.center$ccc,levels = unique(cluster.center$ccc),ordered = T)     
  
  
  p1 <- 
    ggplot(cluster.zcore) +
    annotate(geom = "rect",ymin = -Inf,ymax = Inf,xmin = 5.5,xmax = 6.5,fill = "#66C2A5",alpha = 0.5) +
    annotate(geom = "rect",ymin = -Inf,ymax = Inf,xmin = -Inf,xmax = 5.5,fill = "#FC8D62",alpha = 0.5) +
    annotate(geom = "rect",ymin = -Inf,ymax = Inf,xmin = 6.5,xmax = Inf,fill = "#8DA0CB",alpha = 0.5) +
    
    geom_line(aes(class,int,col = membership,group = ID),alpha = 0.1) +
    geom_line(data=cluster.center,aes(class,int,group = ID),linewidth  = 1,linetype = 3) +
    scale_color_gradient(low = "yellow",high = "red")+
    labs(y = "Z-score",col = "Membership") +
    facet_wrap(ccc ~ .,nrow = 2) +
    theme_bw() +
    theme(legend.position = "right",
          panel.grid = element_blank(),
          axis.title.x = element_blank(),
          axis.text.x =  element_blank(),axis.ticks.x = element_blank(),
          strip.background  = element_blank())
  
  
  to.plot2 <-  cluster.zcore %>% group_by(ccc,cluster,ID) %>% summarise() %>% 
    inner_join(cluster.membership,by = "ID")  %>% 
    left_join(scale.sample,by = "ID")  %>% 
    mutate(c = str_replace(class, "_","\n")) %>% arrange(class)
  to.plot2$c <- factor(to.plot2$c,levels = unique(to.plot2$c),ordered = T)
  
  p2 <- 
    ggplot(to.plot2,aes(sample,ID)) +
    geom_tile(aes(fill  = int ) )+
    facet_grid(cluster ~ c,scales = "free",space = "free") +
    scale_fill_gradient2(low = "blue",mid = "white",high = "red",midpoint = 0) +
    theme_bw() +
    theme(legend.position = "top",
          strip.text.y = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          axis.text = element_blank())
  
  
  pp <- p1 /p2 +plot_layout(heights  = c(1,9))
  
  ggsave(pp,file = paste0("../result/2.cluster.test/cluster",i,".png"),width = 15,height = 15)
  
  
}


