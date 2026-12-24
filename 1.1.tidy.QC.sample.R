library(tidyverse)
library(patchwork)
library(openxlsx)
library(RColorBrewer)
library(vsn)




pg.1 <- read_delim("../search_mESC/nonor/report.pg_matrix.tsv") %>% 
  mutate(cont = str_match(Protein.Group,"cRAP-")) %>% 
  filter(is.na(cont))


df <- pg.1 %>% 
  mutate(ID = str_replace(Protein.Group,";.+","")) %>% 
  select(ID,contains(".raw")) %>% 
  gather(file,int,-ID) %>% 
  mutate(file = as.character(str_replace(file,".+\\\\","")))



sample <- read.xlsx("../resource/sample.xlsx") %>% 
  mutate(file = as.character(str_replace(file,".+\\\\","")))
#sample$sample <- factor(sample$sample,levels = unique(sample$sample),ordered = T)


col.sampleclass <- c("wheat4","grey",brewer.pal(10, "Paired"))
names(col.sampleclass) <- c(unique(sample$class))


df.q <- sample  %>% inner_join(df) %>%  filter(int >0) #%>%
df.q$sample <- factor(df.q$sample,levels = unique(df.q$sample),ordered = T)









#-----
# protein QC 1. protein intensity distribution
#-----




df.irt <- df.q %>% filter(ID == "iRT")

#pbp1 <-
  ggplot(df.q,aes(sample,log10(int),col = class)) +
  geom_boxplot() +
  geom_point(data = df.irt,fill = "tomato",shape =21,size =3,show.legend = F) +
  scale_color_manual(values = col.sampleclass) +
  theme_classic() +
  theme(axis.text.x = element_blank())

#ggsave("boxplot.png",width = 8,height = 4)


  
#-----
# protein QC 2. protein intensity CV
#-----

df.nor <- df.q %>%
  filter(sample == "mESC-1ul" |
           sample  == "mESC-2ul" |
           sample  == "mESC-4ul" |
           sample  == "mESC-6ul" |
           sample  == "mESC-8ul" |
           sample  == "mESC-10ul-1" 
           ) %>% 
  filter(int > 0) %>% 
  group_by(ID) %>% summarise(n=n()) %>%  ungroup() %>% filter(n>5) %>% 
  select(ID) %>% left_join(df.q) %>% 
  filter(sample == "mESC-1ul" |
           sample  == "mESC-2ul" |
           sample  == "mESC-4ul" |
           sample  == "mESC-6ul" |
           sample  == "mESC-8ul" |
           sample  == "mESC-10ul-1" 
  ) 

df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 
c.cv.30 <- df.cv %>%  ungroup() %>% filter(cv < 0.3) 
p.30 <- max(c.cv.30$proportion)

c.cv.20 <- df.cv %>%  ungroup() %>% filter(cv < 0.2) 
p.20 <- max(c.cv.20$proportion)

pcvsum <- 
ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(p.30)," PGs CV <30%"),hjust = 0,size = 2) +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(p.20)," PGs CV <2%"),hjust = 0,size = 2) +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = "none")


pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot()+
  
  scale_color_brewer(palette = "Set1") +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = median(df.cv.ca$cv),lty = 3,col = "grey") +
  theme_void() +
  theme(legend.position = "none")


#pcv1 <- 
  pcvbp /pcvsum +plot_layout(heights = c(1,9))
#ggsave("CV.png",width = 3,height = 4)

tocor <- df.nor %>% mutate(log = log10(int +1)) %>% 
  select(sample,log,ID) %>% spread(sample,log) %>% select(-ID)





#---- 
# protein QC 3, raw intensity
#----
df.a <- df.q %>% 
  filter(sample == "mESC-1ul" |
           sample  == "mESC-2ul" |
           sample  == "mESC-4ul" |
           sample  == "mESC-6ul" |
           sample  == "mESC-8ul" |
           sample  == "mESC-10ul-1" 
  ) %>% 
  filter(int>0) %>% 
  select(sample,int,ID) %>% 
  mutate(log = log10(int))


de.miss <-  df.a %>% group_by(ID) %>% summarise(n=n(),.groups = "drop")  %>% 
  filter(n > 5) %>% select(ID)  %>% left_join(df.a) %>% select(ID,sample,int) %>% 
  spread(ID,int)


to.impute <- de.miss
for(i in 2:ncol(to.impute)) {
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
}


df.impute <- to.impute %>% 
  gather(ID,int,-sample)



df.mean <- df.impute %>% group_by(ID) %>% summarise(mean = mean(int))



df.case <- df.impute %>% filter(sample == "mESC-1ul") %>% mutate(case = int) %>% select(-int,-sample)  
df.ratio <- df.impute %>% filter(sample != "mESC-1ul") %>% left_join(df.case) %>% 
  mutate(ratio = int/case) %>% 
  mutate(sample = str_replace(str_replace(str_replace(sample,"-1$",""),"mESC-",""),"ul","ng-1ng"))
df.ratio$sample <- factor(df.ratio$sample,levels = unique(df.ratio$sample),ordered = T)


library(ggpubr)

formula <- y ~ poly(x, 3, raw = TRUE)




p1 <-
ggplot(df.ratio,aes(log10(case),log10(int),col  = sample)) +
  geom_point(alpha = 0.1,size = 0.2) +
  stat_cor(show.legend = F) +
  scale_color_brewer(palette = "Set1") +
  xlim(2.5,8.5) +
  ylim(2.5,8.5) +
  labs(col ="",x = expression(log[10]*'(Intensity of 1ug)'),y = expression(log[10]*'(Intensity)')) +
  guides(colour = guide_legend(override.aes = list(alpha = 1,size = 2))) +
  theme_classic() +
  theme(legend.position = c(0.8,0.3))

# ggsave(p1,file = "../result/1.global/mESC.raw.log.png",width = 4,height = 4)



#---- 
# protein QC 4, raw intesntiy cor
#----

# correlation 1 
df.cor <- df.impute %>% 
  mutate(load =as.numeric(str_replace(str_match(sample,"\\d+ul"),"ul",""))) %>% 
  group_by(ID) %>% summarise(cor = cor(load, int))  %>% ungroup() %>% 
  left_join(df.mean)

num.cor <- nrow(df.cor)
num.cor.filter <- df.cor %>% filter(cor > 0.9) %>% nrow() 
num.cor.filter/num.cor

df <- data.frame(x = log10(df.cor$mean), y = df.cor$cor)
df$density <- densCols(df$x,df$y, colramp = colorRampPalette(rev(rainbow(10, end = 4/6))))



p1 <- ggplot(df) +
  geom_point(aes(x, y, col = density), size = 1,alpha =0.1) +
  geom_hline(yintercept = 0.9,lty = 3) +
  annotate(geom = "text",x = 7,y = 0.8,
           label = paste0(round(num.cor.filter/num.cor*100,1),"% proteins\nr > 0.9")) +
  ylim(0,1) +
  scale_color_identity() +
  labs(x = expression(log[10]*'(Mean intensity)'),y = "Pearson correlation") +
  theme_classic()

p2 <- ggplot(df,aes(y = y)) +
  geom_histogram(bins = 50,col = "white",fill = "steelblue") +
  geom_hline(yintercept = 0.9,lty = 3) +
  ylim(0,1) +
  theme_void()

p1 +p2 +plot_layout(widths = c(4,1))
# ggsave("../result/1.global/protein.correlation.loading.png",width = 4,height = 4,dpi = 600) 



#---- 
# protein QC 5, raw intensity correlation
#----






cols <- RColorBrewer::brewer.pal(5,"Set1")

df.ratio.m <- df.ratio %>% group_by(sample) %>% summarise(mean = median(ratio))
p2 <- 
  ggplot(df.ratio,aes(log10(int),log2(ratio),col  = sample)) +
  geom_point(alpha = 0.05,shape =1) +
  scale_color_brewer(palette = "Set1") +
  geom_hline(yintercept = log2(df.ratio.m$mean),col = cols,lty = 3) +
  geom_text(data = df.ratio.m,aes(x = 8,y = log2(mean),label = paste0("Median fc: ",round(mean,1))),vjust = 0,size =2  )+
  theme_classic() +
  xlim(3,9) +
  ylim(-2,6)+
  labs(col = "",x = expression(log[10]*'(Mean intensity)'),y = expression(log[2]*'(Fold change)')) +
  theme(legend.position = "none")




p3 <- 
  ggplot(df.ratio,aes(sample,log2(ratio), col = sample)) +
 
  geom_linerange(data = df.ratio.m,aes(xmin = -Inf,xmax = Inf,y = log2(mean)),lty = 3) +
  geom_boxplot(outliers = F)+
  ylim(-2,6)+
  scale_color_brewer(palette = "Set1")   +
  theme_void()+
    labs(col = "") +
  theme(legend.position = "right")

  

p2 +p3 +plot_layout(widths = c(5,1))

# ggsave("../result/1.global/ratio.abundance.png",width = 5,height = 4)















#---------------------------------------------------
#
# normalized
#
#---------------------------------------------------

df.1 <- read_delim("../search_mESC//nonor/report.pg_matrix.tsv") %>% 
  mutate(cont = str_match(Protein.Group,"cRAP-")) %>% 
  filter(is.na(cont))

df.2 <- read_delim("../search_mESC/global/report.pg_matrix.tsv") %>% 
  mutate(cont = str_match(Protein.Group,"cRAP-")) %>% 
  filter(is.na(cont))

df.3 <- read_delim("../search_mESC/rt/report.pg_matrix.tsv") %>% 
  mutate(cont = str_match(Protein.Group,"cRAP-")) %>% 
  filter(is.na(cont))

df.4 <- read_delim("../search_mESC/rt_signal/report.pg_matrix.tsv") %>% 
  mutate(cont = str_match(Protein.Group,"cRAP-")) %>% 
  filter(is.na(cont))



df.q1 <- df.1 %>% 
  mutate(ID = str_replace(Protein.Group,";.+","")) %>% 
  select(ID,contains(".raw")) %>% 
  gather(file,int,-ID) %>% 
  mutate(sample = str_replace_all(str_replace(str_match(file,"\\w+-\\w+.raw"),".raw",""),"mESC-","")) %>% 
  mutate(is = as.character(str_match(sample,"10ng"))) %>% 
  mutate(class = if_else(!is.na(is),"Grad.","10ng"))

df.q2 <- df.2 %>% 
  mutate(ID = str_replace(Protein.Group,";.+","")) %>% 
  select(ID,contains(".raw")) %>% 
  gather(file,int,-ID) %>% 
  mutate(sample = str_replace_all(str_replace(str_match(file,"\\w+-\\w+.raw"),".raw",""),"mESC-","")) %>% 
  mutate(is = as.character(str_match(sample,"10ng"))) %>% 
  mutate(class = if_else(!is.na(is),"Grad.","10ng"))

df.q3 <- df.3 %>% 
  mutate(ID = str_replace(Protein.Group,";.+","")) %>% 
  select(ID,contains(".raw")) %>% 
  gather(file,int,-ID) %>% 
  mutate(sample = str_replace_all(str_replace(str_match(file,"\\w+-\\w+.raw"),".raw",""),"mESC-","")) %>% 
  mutate(is = as.character(str_match(sample,"10ng"))) %>% 
  mutate(class = if_else(!is.na(is),"Grad.","10ng"))

df.q4 <- df.4 %>% 
  mutate(ID = str_replace(Protein.Group,";.+","")) %>% 
  select(ID,contains(".raw")) %>% 
  gather(file,int,-ID) %>% 
  mutate(sample = str_replace_all(str_replace(str_match(file,"\\w+-\\w+.raw"),".raw",""),"mESC-","")) %>% 
  mutate(is = as.character(str_match(sample,"10ng"))) %>% 
  mutate(class = if_else(!is.na(is),"Grad.","10ng"))



# nor

to.nor <- df.q1 %>% 
  filter(int >0) %>% 
  group_by(sample) %>% summarise(median = median(int),mean = mean(int),sum = sum(int)) 

nor.median <- df.q1 %>% 
  filter(int > 0) %>% 
  left_join(to.nor) %>% 
  mutate(nor = int/median * mean(to.nor$median))

nor.mean <- df.q1 %>% 
  filter(int > 0) %>% 
  left_join(to.nor) %>% 
  mutate(nor = int/mean * mean(to.nor$mean))

nor.sum <- df.q1 %>% 
  filter(int > 0) %>% 
  left_join(to.nor) %>% 
  mutate(nor = int/sum * mean(to.nor$sum))





to.q <- df.q1 %>% 
  filter(int > 0) %>% 
  group_by(ID) %>% summarise(n =n()) %>% filter(n > 6) %>% 
  inner_join(df.q1) %>% 
  select(sample,int,ID) %>% spread(ID,int)


protein.c1 <- df.q1 %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5) 

for(i in 2:ncol(to.q)){
  to.q[,i][is.na(to.q[,i])] <- min(na.omit(to.q[,i])) * 0.5
}


df.impute <- to.q %>% gather(ID,int,-sample) %>% spread(sample,int)
df <- df.impute %>% select(-ID) %>% as.matrix()
rownames(df) <- df.impute$ID

vsn_obj <- vsn2(df, lts.quantile = 1)
df.vsn <- predict(vsn_obj,df) %>% as.data.frame()

nor.vsn <- df.vsn %>% bind_cols(data.frame(ID = row.names(df.vsn))) %>% 
  gather(sample,int,-ID) %>% 
  mutate(nor = 2^int)








#----------------------
# nor accury
#----------------------

method <- "Global normalization"
df.q <- df.q2
to.1 <- protein.c1 %>% 
  inner_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1")   %>% 
  mutate(sample = str_replace(sample,"10ng-1","10ng"))


de.miss <-  to.1 %>% select(sample,int,ID) %>% spread(ID,int)
to.impute <- de.miss
for(i in 2:ncol(to.impute)) {
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
}
df.impute <- to.impute %>% gather(ID,int,-sample)

df.mean <- df.impute %>% group_by(ID) %>% summarise(mean = mean(int))
df.case <- df.impute %>% filter(sample == "1ng") %>% mutate(case = int) %>% select(-int,-sample)  
df.ratio <- df.impute %>% filter(sample != "1ng") %>% 
  left_join(df.case) %>% mutate(ratio = int/case) %>% 
  left_join(df.mean) %>% 
  mutate(sample = str_replace(sample,"ng","ng/1ng"))

to.p <- data.frame(sample = c("2ng/1ng","4ng/1ng","6ng/1ng","8ng/1ng","10ng/1ng")) %>% left_join(df.ratio)
to.p$sample <- factor(to.p$sample,levels = unique(to.p$sample),ordered = T)

df.irt <- to.p %>% filter(ID == "iRT")
df.ratio.m <- to.p %>% group_by(sample) %>% summarise(mean = mean(ratio))

fc2 <- to.p %>% mutate(is= if_else(ratio >1/2 & ratio  <2, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


fc1.5 <- to.p %>% mutate(is= if_else(ratio >1/1.5 & ratio  <1.5, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


p1 <- ggplot(to.p,aes(log10(mean),log2(ratio))) +
  facet_grid(.~sample ) +
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = 1,ymax = Inf,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -Inf,ymax = -1,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = log2(1.5),ymax = 1,fill = "green3",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -1,ymax = -log2(1.5),fill = "green3",alpha = 0.1)+
  geom_point(alpha = 0.05,shape =21,size =1) +
  geom_point(data = df.irt,fill = "tomato",shape = 21) +
  geom_text(data =fc2,size =3,col = "red4",
            aes(x = 5, y = 1.2,label = paste0(round(per*100,1),"% PGs' fc<2")),show.legend = F) +
  geom_text(data =fc1.5,size =3,col = "green3",
            aes(x = 6, y = 0.8,label = paste0(round(per*100,1),"% PGs' fc<1.5")),show.legend = F) +
  
  theme_bw() +
  xlim(3,9) +
  ylim(-2,2) +
  labs(x = expression(log[10]*'(Mean intensity)'),
       y = expression(log[2]*'(Fold change)'),
       subtitle = method) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"))

#ggsave(paste0("nor.accuracy.",method,".png"),width = 10,height = 3)





#
method <- "RT-dep. normalization"
df.q <- df.q3
to.1 <- protein.c1 %>% 
  inner_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1")   %>% 
  mutate(sample = str_replace(sample,"10ng-1","10ng"))


de.miss <-  to.1 %>% select(sample,int,ID) %>% spread(ID,int)
to.impute <- de.miss
for(i in 2:ncol(to.impute)) {
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
}
df.impute <- to.impute %>% gather(ID,int,-sample)

df.mean <- df.impute %>% group_by(ID) %>% summarise(mean = mean(int))
df.case <- df.impute %>% filter(sample == "1ng") %>% mutate(case = int) %>% select(-int,-sample)  
df.ratio <- df.impute %>% filter(sample != "1ng") %>% 
  left_join(df.case) %>% mutate(ratio = int/case) %>% 
  left_join(df.mean) %>% 
  mutate(sample = str_replace(sample,"ng","ng/1ng"))

to.p <- data.frame(sample = c("2ng/1ng","4ng/1ng","6ng/1ng","8ng/1ng","10ng/1ng")) %>% left_join(df.ratio)
to.p$sample <- factor(to.p$sample,levels = unique(to.p$sample),ordered = T)

df.irt <- to.p %>% filter(ID == "iRT")
df.ratio.m <- to.p %>% group_by(sample) %>% summarise(mean = mean(ratio))

fc2 <- to.p %>% mutate(is= if_else(ratio >1/2 & ratio  <2, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


fc1.5 <- to.p %>% mutate(is= if_else(ratio >1/1.5 & ratio  <1.5, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


p2 <- ggplot(to.p,aes(log10(mean),log2(ratio))) +
  facet_grid(.~sample ) +
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = 1,ymax = Inf,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -Inf,ymax = -1,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = log2(1.5),ymax = 1,fill = "green3",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -1,ymax = -log2(1.5),fill = "green3",alpha = 0.1)+
  geom_point(alpha = 0.05,shape =21,size =1) +
  geom_point(data = df.irt,fill = "tomato",shape = 21) +
  geom_text(data =fc2,size =3,col = "red4",
            aes(x = 5, y = 1.2,label = paste0(round(per*100,1),"% PGs' fc<2")),show.legend = F) +
  geom_text(data =fc1.5,size =3,col = "green3",
            aes(x = 6, y = 0.8,label = paste0(round(per*100,1),"% PGs' fc<1.5")),show.legend = F) +
  theme_bw() +
  xlim(3,9) +
  ylim(-2,2) +
  labs(x = expression(log[10]*'(Mean intensity)'),
       y = expression(log[2]*'(Fold change)'),
       subtitle = method) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"))

#
method <- "RT & sig.-dep. normalization"
df.q <- df.q4
to.1 <- protein.c1 %>% 
  inner_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1")   %>% 
  mutate(sample = str_replace(sample,"10ng-1","10ng"))


de.miss <-  to.1 %>% select(sample,int,ID) %>% spread(ID,int)
to.impute <- de.miss
for(i in 2:ncol(to.impute)) {
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
}
df.impute <- to.impute %>% gather(ID,int,-sample)

df.mean <- df.impute %>% group_by(ID) %>% summarise(mean = mean(int))
df.case <- df.impute %>% filter(sample == "1ng") %>% mutate(case = int) %>% select(-int,-sample)  
df.ratio <- df.impute %>% filter(sample != "1ng") %>% 
  left_join(df.case) %>% mutate(ratio = int/case) %>% 
  left_join(df.mean) %>% 
  mutate(sample = str_replace(sample,"ng","ng/1ng"))

to.p <- data.frame(sample = c("2ng/1ng","4ng/1ng","6ng/1ng","8ng/1ng","10ng/1ng")) %>% left_join(df.ratio)
to.p$sample <- factor(to.p$sample,levels = unique(to.p$sample),ordered = T)

df.irt <- to.p %>% filter(ID == "iRT")
df.ratio.m <- to.p %>% group_by(sample) %>% summarise(mean = mean(ratio))

fc2 <- to.p %>% mutate(is= if_else(ratio >1/2 & ratio  <2, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


fc1.5 <- to.p %>% mutate(is= if_else(ratio >1/1.5 & ratio  <1.5, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


p3 <- ggplot(to.p,aes(log10(mean),log2(ratio))) +
  facet_grid(.~sample ) +
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = 1,ymax = Inf,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -Inf,ymax = -1,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = log2(1.5),ymax = 1,fill = "green3",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -1,ymax = -log2(1.5),fill = "green3",alpha = 0.1)+
  geom_point(alpha = 0.05,shape =21,size =1) +
  geom_point(data = df.irt,fill = "tomato",shape = 21) +
  geom_text(data =fc2,size =3,col = "red4",
            aes(x = 5, y = 1.2,label = paste0(round(per*100,1),"% PGs' fc<2")),show.legend = F) +
  geom_text(data =fc1.5,size =3,col = "green3",
            aes(x = 6, y = 0.8,label = paste0(round(per*100,1),"% PGs' fc<1.5")),show.legend = F) +
  theme_bw() +
  xlim(3,9) +
  ylim(-2,2) +
  labs(x = expression(log[10]*'(Mean intensity)'),
       y = expression(log[2]*'(Fold change)'),
       subtitle = method) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"))





#
method <- "Mean normalization"
df.q <- nor.mean %>% mutate(int = nor)
to.1 <- protein.c1 %>% 
  inner_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1")   %>% 
  mutate(sample = str_replace(sample,"10ng-1","10ng"))


de.miss <-  to.1 %>% select(sample,int,ID) %>% spread(ID,int)
to.impute <- de.miss
for(i in 2:ncol(to.impute)) {
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
}
df.impute <- to.impute %>% gather(ID,int,-sample)

df.mean <- df.impute %>% group_by(ID) %>% summarise(mean = mean(int))
df.case <- df.impute %>% filter(sample == "1ng") %>% mutate(case = int) %>% select(-int,-sample)  
df.ratio <- df.impute %>% filter(sample != "1ng") %>% 
  left_join(df.case) %>% mutate(ratio = int/case) %>% 
  left_join(df.mean) %>% 
  mutate(sample = str_replace(sample,"ng","ng/1ng"))

to.p <- data.frame(sample = c("2ng/1ng","4ng/1ng","6ng/1ng","8ng/1ng","10ng/1ng")) %>% left_join(df.ratio)
to.p$sample <- factor(to.p$sample,levels = unique(to.p$sample),ordered = T)

df.irt <- to.p %>% filter(ID == "iRT")
df.ratio.m <- to.p %>% group_by(sample) %>% summarise(mean = mean(ratio))

fc2 <- to.p %>% mutate(is= if_else(ratio >1/2 & ratio  <2, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


fc1.5 <- to.p %>% mutate(is= if_else(ratio >1/1.5 & ratio  <1.5, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


p4 <- ggplot(to.p,aes(log10(mean),log2(ratio))) +
  facet_grid(.~sample ) +
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = 1,ymax = Inf,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -Inf,ymax = -1,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = log2(1.5),ymax = 1,fill = "green3",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -1,ymax = -log2(1.5),fill = "green3",alpha = 0.1)+
  geom_point(alpha = 0.05,shape =21,size =1) +
  geom_point(data = df.irt,fill = "tomato",shape = 21) +
  geom_text(data =fc2,size =3,col = "red4",
            aes(x = 5, y = 1.2,label = paste0(round(per*100,1),"% PGs' fc<2")),show.legend = F) +
  geom_text(data =fc1.5,size =3,col = "green3",
            aes(x = 6, y = 0.8,label = paste0(round(per*100,1),"% PGs' fc<1.5")),show.legend = F) +
  theme_bw() +
  xlim(3,9) +
  ylim(-2,2) +
  labs(x = expression(log[10]*'(Mean intensity)'),
       y = expression(log[2]*'(Fold change)'),
       subtitle = method) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"))




#
method <- "Median normalization"
df.q <- nor.median %>% mutate(int = nor)
to.1 <- protein.c1 %>% 
  inner_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1")   %>% 
  mutate(sample = str_replace(sample,"10ng-1","10ng"))


de.miss <-  to.1 %>% select(sample,int,ID) %>% spread(ID,int)
to.impute <- de.miss
for(i in 2:ncol(to.impute)) {
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
}
df.impute <- to.impute %>% gather(ID,int,-sample)

df.mean <- df.impute %>% group_by(ID) %>% summarise(mean = mean(int))
df.case <- df.impute %>% filter(sample == "1ng") %>% mutate(case = int) %>% select(-int,-sample)  
df.ratio <- df.impute %>% filter(sample != "1ng") %>% 
  left_join(df.case) %>% mutate(ratio = int/case) %>% 
  left_join(df.mean) %>% 
  mutate(sample = str_replace(sample,"ng","ng/1ng"))

to.p <- data.frame(sample = c("2ng/1ng","4ng/1ng","6ng/1ng","8ng/1ng","10ng/1ng")) %>% left_join(df.ratio)
to.p$sample <- factor(to.p$sample,levels = unique(to.p$sample),ordered = T)

df.irt <- to.p %>% filter(ID == "iRT")
df.ratio.m <- to.p %>% group_by(sample) %>% summarise(mean = mean(ratio))

fc2 <- to.p %>% mutate(is= if_else(ratio >1/2 & ratio  <2, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


fc1.5 <- to.p %>% mutate(is= if_else(ratio >1/1.5 & ratio  <1.5, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


p5 <- ggplot(to.p,aes(log10(mean),log2(ratio))) +
  facet_grid(.~sample ) +
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = 1,ymax = Inf,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -Inf,ymax = -1,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = log2(1.5),ymax = 1,fill = "green3",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -1,ymax = -log2(1.5),fill = "green3",alpha = 0.1)+
  geom_point(alpha = 0.05,shape =21,size =1) +
  geom_point(data = df.irt,fill = "tomato",shape = 21) +
  geom_text(data =fc2,size =3,col = "red4",
            aes(x = 5, y = 1.2,label = paste0(round(per*100,1),"% PGs' fc<2")),show.legend = F) +
  geom_text(data =fc1.5,size =3,col = "green3",
            aes(x = 6, y = 0.8,label = paste0(round(per*100,1),"% PGs' fc<1.5")),show.legend = F) +
  theme_bw() +
  xlim(3,9) +
  ylim(-2,2) +
  labs(x = expression(log[10]*'(Mean intensity)'),
       y = expression(log[2]*'(Fold change)'),
       subtitle = method) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"))






#
method <- "Sum normalization"
df.q <- nor.sum %>% mutate(int = nor)
to.1 <- protein.c1 %>% 
  inner_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1")   %>% 
  mutate(sample = str_replace(sample,"10ng-1","10ng"))


de.miss <-  to.1 %>% select(sample,int,ID) %>% spread(ID,int)
to.impute <- de.miss
for(i in 2:ncol(to.impute)) {
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
}
df.impute <- to.impute %>% gather(ID,int,-sample)

df.mean <- df.impute %>% group_by(ID) %>% summarise(mean = mean(int))
df.case <- df.impute %>% filter(sample == "1ng") %>% mutate(case = int) %>% select(-int,-sample)  
df.ratio <- df.impute %>% filter(sample != "1ng") %>% 
  left_join(df.case) %>% mutate(ratio = int/case) %>% 
  left_join(df.mean) %>% 
  mutate(sample = str_replace(sample,"ng","ng/1ng"))

to.p <- data.frame(sample = c("2ng/1ng","4ng/1ng","6ng/1ng","8ng/1ng","10ng/1ng")) %>% left_join(df.ratio)
to.p$sample <- factor(to.p$sample,levels = unique(to.p$sample),ordered = T)

df.irt <- to.p %>% filter(ID == "iRT")
df.ratio.m <- to.p %>% group_by(sample) %>% summarise(mean = mean(ratio))

fc2 <- to.p %>% mutate(is= if_else(ratio >1/2 & ratio  <2, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


fc1.5 <- to.p %>% mutate(is= if_else(ratio >1/1.5 & ratio  <1.5, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


p6 <- ggplot(to.p,aes(log10(mean),log2(ratio))) +
  facet_grid(.~sample ) +
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = 1,ymax = Inf,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -Inf,ymax = -1,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = log2(1.5),ymax = 1,fill = "green3",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -1,ymax = -log2(1.5),fill = "green3",alpha = 0.1)+
  geom_point(alpha = 0.05,shape =21,size =1) +
  geom_point(data = df.irt,fill = "tomato",shape = 21) +
  geom_text(data =fc2,size =3,col = "red4",
            aes(x = 5, y = 1.2,label = paste0(round(per*100,1),"% PGs' fc<2")),show.legend = F) +
  geom_text(data =fc1.5,size =3,col = "green3",
            aes(x = 6, y = 0.8,label = paste0(round(per*100,1),"% PGs' fc<1.5")),show.legend = F) +
  theme_bw() +
  xlim(3,9) +
  ylim(-2,2) +
  labs(x = expression(log[10]*'(Mean intensity)'),
       y = expression(log[2]*'(Fold change)'),
       subtitle = method) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"))










#
method <- "VSN normalization"
df.q <- nor.vsn %>% mutate(int = nor)
to.1 <- protein.c1 %>% 
  inner_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1")   %>% 
  mutate(sample = str_replace(sample,"10ng-1","10ng"))


de.miss <-  to.1 %>% select(sample,int,ID) %>% spread(ID,int)
to.impute <- de.miss
for(i in 2:ncol(to.impute)) {
  to.impute[,i][is.na(to.impute[,i])] <- min(na.omit(to.impute[,i])) * 0.5
}
df.impute <- to.impute %>% gather(ID,int,-sample)

df.mean <- df.impute %>% group_by(ID) %>% summarise(mean = mean(int))
df.case <- df.impute %>% filter(sample == "1ng") %>% mutate(case = int) %>% select(-int,-sample)  
df.ratio <- df.impute %>% filter(sample != "1ng") %>% 
  left_join(df.case) %>% mutate(ratio = int/case) %>% 
  left_join(df.mean) %>% 
  mutate(sample = str_replace(sample,"ng","ng/1ng"))

to.p <- data.frame(sample = c("2ng/1ng","4ng/1ng","6ng/1ng","8ng/1ng","10ng/1ng")) %>% left_join(df.ratio)
to.p$sample <- factor(to.p$sample,levels = unique(to.p$sample),ordered = T)

df.irt <- to.p %>% filter(ID == "iRT")
df.ratio.m <- to.p %>% group_by(sample) %>% summarise(mean = mean(ratio))

fc2 <- to.p %>% mutate(is= if_else(ratio >1/2 & ratio  <2, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


fc1.5 <- to.p %>% mutate(is= if_else(ratio >1/1.5 & ratio  <1.5, "yes","no")) %>% filter(is == "yes" ) %>% 
  group_by(sample) %>% summarise(n=n()) %>% mutate(per = n/length(unique(to.p$ID)))


p7 <- ggplot(to.p,aes(log10(mean),log2(ratio))) +
  facet_grid(.~sample ) +
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = 1,ymax = Inf,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -Inf,ymax = -1,fill = "red4",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = log2(1.5),ymax = 1,fill = "green3",alpha = 0.1)+
  annotate(geom = "rect",xmin = -Inf,xmax = Inf,ymin = -1,ymax = -log2(1.5),fill = "green3",alpha = 0.1)+
  geom_point(alpha = 0.05,shape =21,size =1) +
  geom_point(data = df.irt,fill = "tomato",shape = 21) +
  geom_text(data =fc2,size =3,col = "red4",
            aes(x = 5, y = 1.2,label = paste0(round(per*100,1),"% PGs' fc<2")),show.legend = F) +
  geom_text(data =fc1.5,size =3,col = "green3",
            aes(x = 6, y = 0.8,label = paste0(round(per*100,1),"% PGs' fc<1.5")),show.legend = F) +
  theme_bw() +
  xlim(3,9) +
  ylim(-2,2) +
  labs(x = expression(log[10]*'(Mean intensity)'),
       y = expression(log[2]*'(Fold change)'),
       subtitle = method) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"))









p11 <- p1 + theme(axis.title.x = element_blank())
p55 <- p5 + theme(axis.title = element_blank())
p22 <- p2 + theme(axis.title.x = element_blank())
p66 <- p6 + theme(axis.title = element_blank())
p77 <- p7 + theme(axis.title.y = element_blank())

p11+p55+p22+p66+p3+p77 + plot_layout(ncol = 2)

# ggsave("../result/1.global/nor.accuracy.png",width = 16,height = 6)



#----- no -----


protein.c1 <- df.q1 %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5) 

protein.c2 <- df.q1 %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5)



df.q <- df.q1
to.1 <- protein.c1 %>% 
  left_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  mutate(class = "loading grad.")

df.nor <- protein.c2 %>% 
  left_join(df.q) %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  mutate(class = "loading 10ng") %>% 
  bind_rows(to.1)


df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 



c.cv.30 <- df.cv %>%   filter(cv < 0.3)  %>% top_n(n=1,wt = cv)
c.cv.20 <- df.cv %>%   filter(cv < 0.2)  %>% top_n(n=1,wt = cv)


pcvsum <- 
  ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(c.cv.30$proportion[1])," PGs CV <30%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.3,y = 0.8,label = paste0(scales::percent(c.cv.30$proportion[2])," PGs CV <30%"),hjust = 0,size = 2,col = "steelblue") +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(c.cv.20$proportion[1])," PGs CV <20%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0("0% PGs CV <20%"),hjust = 0,size = 2,col = "steelblue") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = c(0.8,0.3),
        legend.background = element_blank())


pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot(outlier.size = 0.1)+
  scale_x_continuous(limits = c(0,1)) +
  scale_color_brewer(palette = "Set1") +
  geom_vline(xintercept = c(0.2,0.3),lty = 3,col = "grey") +
  labs(subtitle = "No normalization") +
  theme_void() +
  theme(legend.position = "none")


p1 <- pcvbp /pcvsum +plot_layout(heights = c(1,9))




#----- global -----

protein.c1 <- df.q2 %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5) 

protein.c2 <- df.q2 %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5)



df.q <- df.q2
to.1 <- protein.c1 %>% 
  left_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  mutate(class = "loading grad.")

df.nor <- protein.c2 %>% 
  left_join(df.q) %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  mutate(class = "loading 10ng") %>% 
  bind_rows(to.1)


df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 



c.cv.30 <- df.cv %>%   filter(cv < 0.3)  %>% top_n(n=1,wt = cv)
c.cv.20 <- df.cv %>%   filter(cv < 0.2)  %>% top_n(n=1,wt = cv)


pcvsum <- 
  ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(c.cv.30$proportion[1])," PGs CV <30%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.3,y = 0.8,label = paste0(scales::percent(c.cv.30$proportion[2])," PGs CV <30%"),hjust = 0,size = 2,col = "steelblue") +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(c.cv.20$proportion[1])," PGs CV <20%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0(scales::percent(c.cv.20$proportion[2])," PGs CV <20%"),hjust = 0,size = 2,col = "steelblue") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = c(0.8,0.3))


pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot(outlier.size = 0.1)+
  scale_x_continuous(limits = c(0,1)) +
  scale_color_brewer(palette = "Set1") +
  geom_vline(xintercept = c(0.2,0.3),lty = 3,col = "grey") +
  labs(subtitle = "Global normalization") +
  theme_void() +
  theme(legend.position = "none")


p2 <- pcvbp /pcvsum +plot_layout(heights = c(1,9))


#----- rt ------


protein.c1 <- df.q3 %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5) 

protein.c2 <- df.q3 %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5)



df.q <- df.q3
to.1 <- protein.c1 %>% 
  left_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  mutate(class = "loading grad.")

df.nor <- protein.c2 %>% 
  left_join(df.q) %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  mutate(class = "loading 10ng") %>% 
  bind_rows(to.1)


df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 



c.cv.30 <- df.cv %>%   filter(cv < 0.3)  %>% top_n(n=1,wt = cv)
c.cv.20 <- df.cv %>%   filter(cv < 0.2)  %>% top_n(n=1,wt = cv)


pcvsum <- 
  ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(c.cv.30$proportion[1])," PGs CV <30%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.3,y = 0.8,label = paste0(scales::percent(c.cv.30$proportion[2])," PGs CV <30%"),hjust = 0,size = 2,col = "steelblue") +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(c.cv.20$proportion[1])," PGs CV <20%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0(scales::percent(c.cv.20$proportion[2])," PGs CV <20%"),hjust = 0,size = 2,col = "steelblue") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = c(0.8,0.3))


pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot(outlier.size = 0.1)+
  scale_x_continuous(limits = c(0,1)) +
  scale_color_brewer(palette = "Set1") +
  geom_vline(xintercept = c(0.2,0.3),lty = 3,col = "grey") +
  labs(subtitle = "RT-dep. normalization") +
  theme_void() +
  theme(legend.position = "none")


p3 <- pcvbp /pcvsum +plot_layout(heights = c(1,9))





#----- rt sigal -----


protein.c1 <- df.q4 %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5) 

protein.c2 <- df.q4 %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  filter(int >0) %>% 
  group_by(ID) %>% summarise(n = n()) %>% filter(n>5)



df.q <- df.q4
to.1 <- protein.c1 %>% 
  left_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  mutate(class = "loading grad.")

df.nor <- protein.c2 %>% 
  left_join(df.q) %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  mutate(class = "loading 10ng") %>% 
  bind_rows(to.1)


df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 



c.cv.30 <- df.cv %>%   filter(cv < 0.3)  %>% top_n(n=1,wt = cv)
c.cv.20 <- df.cv %>%   filter(cv < 0.2)  %>% top_n(n=1,wt = cv)


pcvsum <- 
  ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(c.cv.30$proportion[1])," PGs CV <30%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.3,y = 0.8,label = paste0(scales::percent(c.cv.30$proportion[2])," PGs CV <30%"),hjust = 0,size = 2,col = "steelblue") +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(c.cv.20$proportion[1])," PGs CV <20%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0(scales::percent(c.cv.20$proportion[2])," PGs CV <20%"),hjust = 0,size = 2,col = "steelblue") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = c(0.8,0.3))


pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot(outlier.size = 0.1)+
  scale_x_continuous(limits = c(0,1)) +
  scale_color_brewer(palette = "Set1") +
  geom_vline(xintercept = c(0.2,0.3),lty = 3,col = "grey") +
  labs(subtitle = "RT & signal-dep. normalization") +
  theme_void() +
  theme(legend.position = "none")


p4 <- pcvbp /pcvsum +plot_layout(heights = c(1,9))





#----- mean ------
method <- "Mean"

df.q<- nor.mean %>% mutate(int = nor)


to.1 <- protein.c1 %>% 
  left_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  mutate(class = "loading grad.")


df.nor <- protein.c2 %>% 
  left_join(df.q) %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  mutate(class = "loading 10ng") %>% 
  bind_rows(to.1)




df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 


c.cv.30 <- df.cv %>%   filter(cv < 0.3)  %>% top_n(n=1,wt = cv)
c.cv.20 <- df.cv %>%   filter(cv < 0.2)  %>% top_n(n=1,wt = cv)


pcvsum <- 
  ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(c.cv.30$proportion[1])," PGs CV <30%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.3,y = 0.8,label = paste0(scales::percent(c.cv.30$proportion[2])," PGs CV <30%"),hjust = 0,size = 2,col = "steelblue") +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(c.cv.20$proportion[1])," PGs CV <20%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0(scales::percent(c.cv.20$proportion[2])," PGs CV <20%"),hjust = 0,size = 2,col = "steelblue") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = c(0.8,0.3))


pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot(outlier.size = 0.1)+
  scale_x_continuous(limits = c(0,1)) +
  scale_color_brewer(palette = "Set1") +
  geom_vline(xintercept = c(0.2,0.3),lty = 3,col = "grey") +
  labs(subtitle = paste0(method," normalization")) +
  theme_void() +
  theme(legend.position = "none")


p5 <- pcvbp /pcvsum +plot_layout(heights = c(1,9))






method <- "Median"
df.q<- nor.median %>% mutate(int = nor)



to.1 <- protein.c1 %>% 
  left_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  mutate(class = "loading grad.")


df.nor <- protein.c2 %>% 
  left_join(df.q) %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  mutate(class = "loading 10ng") %>% 
  bind_rows(to.1)




df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 


c.cv.30 <- df.cv %>%   filter(cv < 0.3)  %>% top_n(n=1,wt = cv)
c.cv.20 <- df.cv %>%   filter(cv < 0.2)  %>% top_n(n=1,wt = cv)


pcvsum <- 
  ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(c.cv.30$proportion[1])," PGs CV <30%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.3,y = 0.8,label = paste0(scales::percent(c.cv.30$proportion[2])," PGs CV <30%"),hjust = 0,size = 2,col = "steelblue") +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(c.cv.20$proportion[1])," PGs CV <20%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0(scales::percent(c.cv.20$proportion[2])," PGs CV <20%"),hjust = 0,size = 2,col = "steelblue") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = c(0.8,0.3))


pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot(outlier.size = 0.1)+
  scale_x_continuous(limits = c(0,1)) +
  scale_color_brewer(palette = "Set1") +
  geom_vline(xintercept = c(0.2,0.3),lty = 3,col = "grey") +
  labs(subtitle = paste0(method," normalization")) +
  theme_void() +
  theme(legend.position = "none")


p6 <- pcvbp /pcvsum +plot_layout(heights = c(1,9))



#----- sum -----

method <- "Sum"

to.1 <- protein.c1 %>% 
  left_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  mutate(class = "loading grad.")


df.nor <- protein.c2 %>% 
  left_join(df.q) %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  mutate(class = "loading 10ng") %>% 
  bind_rows(to.1)




df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 


c.cv.30 <- df.cv %>%   filter(cv < 0.3)  %>% top_n(n=1,wt = cv)
c.cv.20 <- df.cv %>%   filter(cv < 0.2)  %>% top_n(n=1,wt = cv)


pcvsum <- 
  ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(c.cv.30$proportion[1])," PGs CV <30%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.3,y = 0.8,label = paste0(scales::percent(c.cv.30$proportion[2])," PGs CV <30%"),hjust = 0,size = 2,col = "steelblue") +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(c.cv.20$proportion[1])," PGs CV <20%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0(scales::percent(c.cv.20$proportion[2])," PGs CV <20%"),hjust = 0,size = 2,col = "steelblue") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = c(0.8,0.3))


pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot(outlier.size = 0.1)+
  scale_x_continuous(limits = c(0,1)) +
  scale_color_brewer(palette = "Set1") +
  geom_vline(xintercept = c(0.2,0.3),lty = 3,col = "grey") +
  labs(subtitle = paste0(method," normalization")) +
  theme_void() +
  theme(legend.position = "none")


p7 <- pcvbp /pcvsum +plot_layout(heights = c(1,9))


#----- VSN -----

method <- "VSN"
df.q<- nor.vsn %>% mutate(int = nor)

to.1 <- protein.c1 %>% 
  left_join(df.q) %>% 
  filter(sample == "1ng" |
           sample == "2ng"|
           sample == "4ng"|
           sample == "6ng"|
           sample == "8ng"|
           sample == "10ng-1") %>% 
  mutate(class = "loading grad.")


df.nor <- protein.c2 %>% 
  left_join(df.q) %>% 
  filter(sample == "10ng-1" |
           sample == "10ng-2"|
           sample == "10ng-3"|
           sample == "10ng-4"|
           sample == "10ng-5"|
           sample == "10ng-6") %>% 
  mutate(class = "loading 10ng") %>% 
  bind_rows(to.1)


df.cv.ca <- df.nor %>% group_by(class,ID) %>% summarise(cv = sd(int)/mean(int) ) %>% filter(cv > 0)
df.cv.count <- df.cv.ca %>% group_by(class) %>% summarise(sum = n())


df.cv <- df.cv.ca %>%
  group_by(class,cv) %>% summarise(n = n()) %>%
  mutate(cumsum =cumsum(n) ) %>% 
  left_join(df.cv.count) %>% 
  mutate(proportion = cumsum/sum) 


c.cv.30 <- df.cv %>%   filter(cv < 0.3)  %>% top_n(n=1,wt = cv)
c.cv.20 <- df.cv %>%   filter(cv < 0.2)  %>% top_n(n=1,wt = cv)


pcvsum <- 
  ggplot(df.cv,aes(cv,proportion,col=class)) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  scale_y_continuous(labels = scales::percent) +
  scale_x_continuous(labels = scales::percent,limits = c(0,1)) +
  geom_vline(xintercept = 0.3,lty = 3,col = "grey") +
  geom_vline(xintercept = 0.2,lty = 3,col = "grey") +
  annotate(geom = "text",x = 0.3,y = 0.9,label = paste0(scales::percent(c.cv.30$proportion[1])," PGs CV <30%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.3,y = 0.8,label = paste0(scales::percent(c.cv.30$proportion[2])," PGs CV <30%"),hjust = 0,size = 2,col = "steelblue") +
  annotate(geom = "text",x = 0.2,y = 0.7,label = paste0(scales::percent(c.cv.20$proportion[1])," PGs CV <20%"),hjust = 0,size = 2,col = "red") +
  annotate(geom = "text",x = 0.2,y = 0.6,label = paste0(scales::percent(c.cv.20$proportion[2])," PGs CV <20%"),hjust = 0,size = 2,col = "steelblue") +
  theme_classic() +
  labs(x = "Coefficient of variation", y = "Proportion",col = "") +
  theme(legend.position = c(0.8,0.3))



pcvbp <- ggplot(df.cv.ca,aes(cv,class,col=class)) +
  geom_boxplot(outlier.size = 0.1)+
  scale_x_continuous(limits = c(0,1)) +
  scale_color_brewer(palette = "Set1") +
  geom_vline(xintercept = c(0.2,0.3),lty = 3,col = "grey") +
  labs(subtitle = paste0(method," normalization")) +
  theme_void() +
  theme(legend.position = "none")


p8 <- pcvbp /pcvsum +plot_layout(heights = c(1,9))


#----- summary plot -----
p1
ggsave("../result/1.global/cv.1.png",width = 3,height = 3)
p2
ggsave("../result/1.global/cv.2.png",width = 3,height = 3)
p3
ggsave("../result/1.global/cv.3.png",width = 3,height = 3)
p4
ggsave("../result/1.global/cv.4.png",width = 3,height = 3)
p5
ggsave("../result/1.global/cv.5.png",width = 3,height = 3)
p6
ggsave("../result/1.global/cv.6.png",width = 3,height = 3)
p7
ggsave("../result/1.global/cv.7.png",width = 3,height = 3)
p8
ggsave("../result/1.global/cv.8.png",width = 3,height = 3)


