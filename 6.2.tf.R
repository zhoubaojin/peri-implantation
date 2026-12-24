#------------------------------
# transcription factor analysis
#
# 1. AnimalTF 4.0 annotation + AI manual deleted non-tf
# 2. combine with uniprot annotation with tf function
# 3. circlized
#------------------------------

library(tidyverse)
library(openxlsx)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)


df.cluster <- read.xlsx("../result/2.cluster/cluster.xlsx")
df.tf <- read_delim("../result/0.processing/final.tf.txt") 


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
  filter(genename %in% df.tf$Gene) %>% 
  select(Cluster,genename,ID,sample.class$class[-7]) %>% 
  mutate(Morula_1 = Morula) %>% relocate(Morula_1,.before = E3p5_TE) 







#---------------------------
# heatmap of all tf
#---------------------------




to.heat <- df.q.class  %>% 
  arrange(Cluster,genename)  %>% 
  group_by(genename) %>% top_n(n=1,wt = ID) %>% ungroup()





heat <- to.heat %>% select(-ID,-Cluster,-genename) %>% as.data.frame()
row.names(heat ) <- to.heat$genename


heat[heat > 2.5] <- 2.5
heat[heat < -2.5] <- -2.5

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




col1 <- colorRampPalette(RColorBrewer::brewer.pal(9,"Spectral"))
col.cl <- col1(11)
names(col.cl) <- unique(to.heat$Cluster)






# corr

to.cor <-  to.heat  %>%
  gather(sample,int,-genename,-ID,-Cluster) %>% 
  select(-ID,-Cluster) %>%   spread(genename,int)

df.cor <- data.frame()
for(i in 2:(ncol(to.cor)-1)){
  for(j in (i+1):ncol(to.cor)){
    df.cor.i <- data.frame(from = colnames(to.cor)[i],
                           to = colnames(to.cor)[j],
                           cor = as.numeric(cor(to.cor[,i],to.cor[,j],method = "pearson")))
    df.cor <- df.cor %>% bind_rows(df.cor.i)
  }
}

add.index <- to.heat %>% select(genename,Cluster)
add.index$index <- 1:nrow(add.index)




col.reg <- ggsci::pal_npg(alpha = 0.2)(2)
cor.cut <- 0.8
cor.filter <- df.cor %>% filter(cor > cor.cut | cor < -cor.cut) %>% 
  mutate(color = if_else(cor > 0.5,col.reg[1],col.reg[2])) %>% 
  mutate(genename = from) %>% left_join(add.index) %>% mutate(from.i = index,from.c = Cluster) %>% select(-genename,-index,-Cluster) %>% 
  mutate(genename = to) %>% left_join(add.index) %>% mutate(to.i = index,to.c = Cluster) %>% select(-genename,-index,-Cluster) %>% 
  mutate(i =  as.numeric(from.c) - as.numeric(to.c)) %>% filter(i != 0)




#---------------------------------
#
# circle
#
#---------------------------------

library(circlize) 
split <- to.heat$Cluster
split <- factor(split,levels = unique(split))





do.circle <- T
a1 <- 1.2
a3 <- 12

# b1 <- 1
# b3 <- 9

c1 <- 0.8
c3 <- 6

limit.col <- 2.5


do.circle <- T
if(do.circle) {
pdf("../result/6.key-gene/cluster.tf.pdf",width = 8,height = 8)
  circos.clear()
  
  num.c <- 11
  circos.par(start.degree = 87, gap.after = c(rep(2,num.c-1),10))
  
  
  
  #----- track 1 -----
  heat.type <- to.heat %>%  select(Cluster) %>% as.data.frame()
  row.names(heat.type) <- to.heat$genename
  
  circos.heatmap(heat.type,  cluster = FALSE,
                 split = split,
                 col = col.cl,
                 track.height = 0.02,
                 rownames.side = "outside", # gene name
                 rownames.cex = 0.7,
                 show.sector.labels = F, # splite name
                 bg.border = T
  )
  
  
  
  
  #----- track 2 : epi -------
  col_fun1 = colorRamp2(c(-limit.col, 0, limit.col), c("blue", "white", "red"))
  heat.1 <- heat %>% select(1:6)
  circos.heatmap(heat.1,split = split,col = col_fun1,
                 show.sector.labels = F, # splite name
                 track.height = 0.25, 
                 bg.border = T
  )
  
  
  
  circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
    
    
    if(CELL_META$sector.numeric.index == num.c) { # the last sector
      
      # type
      col_type = col.category[1]
      circos.rect(CELL_META$cell.xlim[2] + convert_x(a1, "mm"), 0,
                  CELL_META$cell.xlim[2] + convert_x(a1 +(a3-a1)/2, "mm"), 6,
                  col = col_type,border = NA)
      

      for(i in 1:6) {
        if(i == 1 ) { col_time = col.time[6]  }
        if(i == 2 ) { col_time = col.time[5]  }
        if(i == 3 ) { col_time = col.time[4]  }
        if(i == 4 ) { col_time = col.time[3]  }
        if(i == 5 ) { col_time = col.time[2]  }
        if(i == 6 ) { col_time = col.time[1]  }
        
        circos.rect(CELL_META$cell.xlim[2] + convert_x(a3-(a3-a1)/2, "mm"), (i-1)*1,
                    CELL_META$cell.xlim[2] + convert_x(a3, "mm"), i*1,
                    col = col_time,border = NA)
        
      }
      
      # col_time = col.time[1]  
      # 
      # circos.rect(CELL_META$cell.xlim[2] + convert_x(a3 -(a3-a1)/3, "mm"), 0,
      #             CELL_META$cell.xlim[2] + convert_x(a3, "mm"), 15,
      #             col = col_time,border = NA)
      # 
      
    }
  },bg.border = NA)
  
  

  #------ track 4 : exe -------
  heat.3 <- heat %>% select(7:12)
  circos.heatmap(heat.3,split = split,col = col_fun1,
                 show.sector.labels = F, # splite name
                 track.height = 0.25, 
                 bg.border = T#, 
                 #         bg.lwd = 1, 
                 #         bg.lty = 1
  )
  
  circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
    
    
    if(CELL_META$sector.numeric.index == num.c) { # the last sector
      
      # type
      col_type = col.category[2]
      circos.rect(CELL_META$cell.xlim[2] + convert_x(c1, "mm"), 0,
                  CELL_META$cell.xlim[2] + convert_x(c1+(c3-c1)/2, "mm"), 6,
                  col = col_type,border = NA)
      
      
      
      
      for(i in 1:6) {
        if(i == 1 ) { col_time = col.time[6]  }
        if(i == 2 ) { col_time = col.time[5]  }
        if(i == 3 ) { col_time = col.time[4]  }
        if(i == 4 ) { col_time = col.time[3]  }
        if(i == 5 ) { col_time = col.time[2]  }
        if(i == 6 ) { col_time = col.time[1]  }
        
        circos.rect(CELL_META$cell.xlim[2] + convert_x(c3-(c3-c1)/2, "mm"), (i-1)*1,
                    CELL_META$cell.xlim[2] + convert_x(c3, "mm"), i*1,
                    col = col_time,border = NA)
        
      }
    }
  },bg.border = NA)
  
  
  
  
  
  
  
  # correlation
  
  for (i in 1:nrow(cor.filter) ) {
    source <- cor.filter[i,5]
    target <- cor.filter[i,7]
    color <- cor.filter[i,4]
    
    
    circos.heatmap.link(source,target,col = color)
    
  }
  
  
  dev.off()
  
  
  
}







