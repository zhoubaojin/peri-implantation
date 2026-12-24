library(tidyverse)
library(openxlsx)
library(RColorBrewer)

load("../resource/mouse.uniprot.function.rda")
df.name <- fun$protein %>% mutate(ID =protein,Gene = genename) %>% select(ID,Gene)
df.raw <- read.xlsx("../result/1.global/intensity.xlsx")
df.sample <- read.xlsx("../resource/sample.xlsx")




col.sampleclass <- c("wheat4","grey",brewer.pal(10, "Paired"))
names(col.sampleclass) <- c(unique(df.sample$class))



df.q.t <- df.raw %>% 
  gather(sample,int,df.sample$sample) %>% 
  left_join(df.sample) %>% 
  filter(class != "mESC") %>% 
  filter(ID != "iRT") %>% 
  filter(int > 0)


method.missing <- 0.1
method.impute <- 0.5
count.pro <- df.q.t %>% 
  group_by(ID) %>% summarise(sn=n()) %>% 
  mutate(per = sn/length(unique(df.q.t$sample)))


df.filter <- count.pro %>% 
  #filter(per > method.missing) 
  filter(sn >=5)

to.impute <- df.filter %>% select(ID) %>% left_join(df.q.t) %>%  select(ID,sample,int) %>% spread(ID,int)
df.impute <- to.impute
for(i in 2:ncol(df.impute)) {
  min <- min(na.omit(df.impute[,i])) * method.impute
  message(i)
  for(j in 1:nrow(df.impute)){
    df.impute[j,i][is.na(df.impute[j,i])] <- min + 0.01* sample(1:9,1)
  }
}


#-----------------
# evaluate imputate
#----------------

df.log <- read.xlsx("../result/intensity.xlsx",sheet = "log10") %>% 
  gather(sample,log,-ID,-Gene) 

#df.log <- df.impute %>% 
#  gather(ID,int,-sample) %>% 
#  mutate(log = log10(int))

m.log <- df.log %>% select(-Gene) %>% spread(ID,log)
to.pca <- m.log %>% select(-sample) %>% as.data.frame()
rownames(to.pca) <- m.log$sample



library(ropls)
pca <- opls(to.pca,
            crossvalI = nrow(to.pca),
            predI = 3)

r2x <- pca@summaryDF[, "R2X(cum)"]
scorex <- round(pca@modelDF$R2X[1]*100,2)
scorey <- round(pca@modelDF$R2X[2]*100,2)
df.score <- data.frame(sample = rownames(pca@scoreMN),
                       p1 = pca@scoreMN[,"p1"],
                       p2 = pca@scoreMN[,"p2"]) 


to.p <- df.sample %>% 
  arrange(time) %>% 
  inner_join(df.score,by = "sample")   %>% 
  mutate(circle = if_else(category == "ICM-EPI","2","1"))


to.p$class <- factor(to.p$class,levels = unique(to.p$class),ordered = T)
#p1  <-
ggplot(to.p,aes(p1,p2)) +
  stat_ellipse(aes(col = class,fill = class,linetype = circle),geom = "polygon",level = 0.95,alpha = 0.2,show.legend = F)+
  scale_color_manual(values = col.sampleclass)+
  scale_fill_manual(values = col.sampleclass) +
  scale_linetype_manual(values = c(1,3)) +
  geom_hline(yintercept = 0, colour = "gray",lty = 3) +
  geom_vline(xintercept = 0, colour = "gray",lty = 3) +
  geom_point(aes(col = class,fill = class)) +
  labs(x = paste0("PC1(",scorex,"%)"),y = paste0("PC2(",scorey,"%)"),col = "",fill = "") +
  theme_classic() +
  theme(
    legend.position = "right")

ggsave("../result/1.global/2.pca.png",width = 5,height = 4)
ggsave("../result/1.global/2.pca.pdf",width = 5,height = 4)




# out
out.log <- df.log %>% 
  select(ID,log,sample) %>% 
  spread(sample,log) %>% 
  left_join(df.name) %>% 
  relocate(Gene,.after = "ID")

out.scale <- to.pca %>% scale() %>% as.data.frame() %>% bind_cols(data.frame(sample = rownames(to.pca)))  %>% 
  gather(ID,scale,-sample) %>% 
  spread(sample,scale)%>% 
  left_join(df.name) %>% 
  relocate(Gene,.after = "ID")

wb <- createWorkbook()
addWorksheet(wb,"raw")
writeData(wb,"raw",df.raw)
addWorksheet(wb,"log10")
writeData(wb,"log10",out.log)
addWorksheet(wb,"zscore")
writeData(wb,"zscore",out.scale)
#saveWorkbook(wb,file = "../result/intensity.xlsx",overwrite = T)
