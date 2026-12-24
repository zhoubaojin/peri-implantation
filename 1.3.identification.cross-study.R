#------------------------------
# cross study
#
#
#------------------------------

library(tidyverse)
library(ggpubr)
library(ggsci)
library(openxlsx)



upper.panel <- function(x, y){
  usr <- par("usr"); on.exit(par(usr))
  par(usr = c(0, 1, 0, 1))
  r <- round(cor(x, y,use = "na.or.complete",method = "pearson" ), 3)
  txt <- paste0("", format(r,nsmall = 3))
  cex.cor <- 0.5/strwidth(txt)
  hcolor = heat.colors(1000)
  rect(xleft = 0,ybottom = 0,xright = 1,ytop = 1,col=hcolor[(1-r)*1000])
  text(0.5, 0.5, txt, cex = cex.cor * r +0.5)
}

lower.panel<-function(x, y){
  df <- data.frame(x,y)
  c <- densCols(x,y, colramp=colorRampPalette(c("black", "white")))
  df$dens <- col2rgb(c)[1,] + 1L
  cols <-  colorRampPalette(c("#000099", "#00FEFF", "#45FE4F",
                              "#FCFF00", "#FF9400", "#FF3100"))(256)
  df$col <- cols[df$dens]
  points(y~x,data=df[order(df$dens),],pch=20,col=col,cex=0.1)
  abline(lm (y~x),lty=3,col="red")
}

load("../resource/mouse.uniprot.function.rda")
mouse.g <- fun$protein %>% select(protein,genename)
df.q <- read.xlsx("../result/1.global/intensity.xlsx") %>%
  left_join(mouse.g,by = c("ID"="protein")) %>% 
  mutate(genename = toupper(genename)) %>% 
  select(genename,contains("E2p5")) 

df.q.mean <- df.q %>% 
  gather(sample,intensity,-genename) %>% 
  filter(intensity > 0 ) %>% 
  group_by(genename) %>% summarise(mean = mean(intensity)) %>% ungroup() %>% 
  filter(!is.na(genename)) 

matrix.m <- df.q %>% filter(genename %in% df.q.mean$genename) %>% 
  filter(!is.na(genename))
matrix.m[,-1] <- log10(matrix.m[,-1])



#----------------------------
# cross-study 1. Wong's human morula
#----------------------------
load("E:/biosoftware/genome/species/human/swissprot/human.swissprot.function.rda")
file.w <- read.xlsx("../resource/publish/normalized.xlsx")
df.w <- file.w %>% mutate(protein = Uniprot.ID) %>% 
  left_join(fun$protein)


df.w.m <- df.w %>% 
  filter(!is.na(genename)) %>% 
  select(genename,contains("orula")) %>% 
  gather(sample,intensity,-genename) %>% 
  filter(intensity >0)


matrix.w.m <- df.w.m %>%
  mutate(log = log10(intensity),genename = toupper(genename)) %>% 
  select(-intensity) %>% spread(sample,log)





matrix.cross <- matrix.w.m %>%
  inner_join(matrix.m) #%>% select(genename,`Morula-2`,`Morula-c3`) %>%
  #mutate( a = `Morula-2`+`Morula-c3`) %>%
#  filter(!is.na(a))

png("../result/1.global/cross_study/morula.wong.png",width = 20,height = 20,units = "cm",res = 200)
pairs(matrix.cross[,-1],lower.panel = lower.panel,upper.panel = upper.panel)
dev.off()






#----------------------------
# cross-study 2. Liu's human morula
#----------------------------
file.h <- read.xlsx("../resource//publish/mmc1.xlsx",sheet = "Human_log2_normalized_withQC")


df.m.h <- file.h %>% 
  mutate(genename = toupper(Gene_Name)) %>% 
  select(genename,contains("Mor")) %>% 
  gather(sample,log,-genename) %>% 
  filter(log>0) 

matrix.cell.h <- df.m.h %>% mutate(genename = toupper(genename))  %>% spread(sample,log)
matrix.cross <- matrix.cell.h %>%  inner_join(matrix.m)  %>% select(-genename)

png("../result/1.global/cross_study/morula.liu.human.png",width = 15,height = 15,units = "cm",res = 200)
pairs(matrix.cross,lower.panel = lower.panel,upper.panel = upper.panel)
dev.off()



#----------------------------
# cross-study 3. Liu's human morula
#----------------------------

file.m <- read.xlsx("../resource//publish/mmc1.xlsx",sheet = "Mouse_log2_normalized_withQC")

df.m.m <- file.m %>% 
  mutate(genename = toupper(Gene_Name))%>% 
  select(genename,contains("Mor")) %>% 
  gather(sample,log,-genename) %>% 
  filter(log>0) 

matrix.cell.m <- df.m.m%>%
  mutate(genename = toupper(genename))  %>% spread(sample,log)

matrix.cross <- matrix.cell.m %>%  inner_join(matrix.m)  %>% select(-genename)

png("../result/1.global/cross_study/morula.liu.mouse.png",width = 15,height = 15,units = "cm",res = 200)
pairs(matrix.cross,lower.panel = lower.panel,upper.panel = upper.panel)
dev.off()


ggVennDiagram::ggVennDiagram(list(this = unique(df.q.mean$genename),
                                  human = unique(df.m.h$genename),
                                  mouse = unique(df.m.m$genename)))



cols <- ggsci::pal_npg()(3)



# mean
# df.ref <- df.w.m %>% 
#   filter(sample == "Morula-c3") %>% 
#   group_by(genename) %>% summarise(mean.ref = mean(intensity)) %>% 
#   inner_join(df.q.mean,by = "genename") #
# 
# df.ref <- df.ref %>% 
#   mutate(type = paste0("Compared with human morula\nOverlap genes: ",length(unique(df.ref$genename))))
# 
# p1 <- ggplot(df.ref,aes(log10(mean.ref),log10(mean))) +
#   geom_point(col = cols[1],alpha = 0.25) +
#   geom_smooth(method = "lm",col =cols[1]) +
#   facet_wrap(type ~.) +
#   stat_cor() +
#   labs(x = expression(log[10]*'(Intensity in Dang\'s study)'),
#        y = expression(log[10]*'(Intensity in this study)')) +
#   theme_classic() +
#   theme(strip.background  = element_rect(linetype = 1,linewidth = 0.5))


# 2
df.ref.h <- df.m.h %>% 
  group_by(genename) %>% summarise(mean.ref = mean(log)) %>% ungroup() %>% 
  inner_join(df.q.mean,by = "genename") 
df.ref.h <- df.ref.h %>% 
  mutate(type = paste0("Comparation with human morula"))#\nOverlap genes: "))
                       #,scales::comma(length(unique(df.ref.h$genename)))))



p2 <- ggplot(df.ref.h,aes(log2(mean.ref),log10(mean))) +
  geom_point(col = cols[2],alpha = 0.25) +
  geom_smooth(method = "lm",col =cols[2]) +
  facet_wrap(type ~.) +
  stat_cor(method = "spearman") +
  labs(x = expression(log[2]*'(Intensity in Zhu\'s study)'),
       y = expression(log[10]*'(Intensity in this study)')) +
  theme_classic() +
  theme(strip.background = element_blank())


# 3
df.ref.m <- df.m.m %>% 
  group_by(genename) %>% summarise(mean.ref = mean(log)) %>% ungroup() %>% 
  inner_join(df.q.mean,by = "genename") 
df.ref.m <- df.ref.m %>% 
  mutate(type = paste0("Comparation with mouse morula"))#\nOverlap genes: "))
                       #scales::comma(length(unique(df.ref.m$genename)))))

p3 <- ggplot(df.ref.m,aes(log2(mean.ref),log10(mean))) +
  geom_point(col = cols[3],alpha = 0.25) +
  geom_smooth(method = "lm",col =cols[3]) +
  facet_wrap(type ~.) +
  stat_cor(method = "spearman") +
  labs(x = expression(log[2]*'(Intensity in Zhu\'s study)'),
       y = expression(log[10]*'(Intensity in this study)')) +
  theme_classic() +
  theme(strip.background = element_blank())

library(patchwork)
p2 
ggsave("../result/1.global/cross_study/morula.mean.human.png",width = 4,height = 4)
ggsave("../result/1.global/cross_study/morula.mean.human.pdf",width = 4,height = 4)
p3 
ggsave("../result/1.global/cross_study/morula.mean.mouse.png",width = 4,height = 4)
ggsave("../result/1.global/cross_study/morula.mean.mouse.pdf",width = 4,height = 4)

