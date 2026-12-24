# ============================================================
# 蛋白互作网络图绘制脚本（ggraph）
# 功能：绘制 STRING 网络，将经典转录因子(TF)标红并放大
#
# 数据来源：cluster4_string_interactions_short_567_nodes.tsv
# TF 标注：AnimalTFDB 4.0 (Mus_musculus_TF.txt)，剔除 6 个非经典蛋白
# 边过滤：combined_score >= 0.7
# ============================================================

library(ggraph)
library(tidygraph)
library(igraph)
library(ggplot2)
library(ggrepel)

library(ggsci)

# ---------- 0. 可调参数 ----------
score_threshold <- 0.7          # 边置信度过滤阈值
tf_size        <- 4             # TF 节点大小
other_size     <- 1.2           # 非 TF 节点大小
tf_color       <- "red"         # TF 颜色
other_color    <- "grey55"      # 非 TF 颜色
label_size     <- 2          # TF 标签字号
seed           <- 42            # 布局随机种子（改它可改变布局）
layout_algo    <- "fr"          # 布局：fr / kk / stress / circle / gem / dh

# ---------- 1. 读取网络边 ----------
# 源文件：node1 列=source，node2 列=target，combined_score=第13列
# 注意：表头行以 "#" 开头（#node1  node2  ...），需手动指定列名


df.tf <- read_delim("../result/0.processing/final.tf.txt") %>% mutate(name = Gene,is_tf = TRUE) %>% 
  group_by(name,is_tf) %>% summarise()

df.cof <- read_delim("../result/0.processing/final.cof.txt") %>%  mutate(name = Gene,is_cof = TRUE) %>% 
  group_by(name,is_cof) %>% summarise()

df.chr <- read_delim("../result/0.processing/final.chr.txt") %>% mutate(name = Gene,is_chr = TRUE) %>% 
group_by(name,is_chr) %>% summarise()



df.cluster <- read.xlsx("../result/2.cluster/cluster.xlsx")




score_threshold <- 0.6

for (cl in unique(df.cluster$Cluster)){
  
  
  
  message(cl)
  
  message("\n\n\n\n\n")
  file <- read_delim( paste0("../result/6.key-gene/netwok/cluster",cl,"_string_interactions_short_nodes.tsv") )
  
  
  
  # 提取需要的三列并过滤
  edges <- file %>% mutate(from = file$`#node1`,to = node2,score = combined_score) %>% 
    select(from,to,score) %>% 
    filter(score > score_threshold)
  
  
  
  # ---------- 2. 构建节点表并标记 TF ----------
  all_nodes <- unique(c(edges$from, edges$to))
  
  
  
  
  
  nodes <- data.frame(name = all_nodes) %>% 
    left_join(df.tf) %>% 
    left_join(df.cof) %>% 
    left_join(df.chr) %>% 
    mutate(type = if_else(!is.na(is_tf),"TF",if_else(!is.na(is_cof),"Co-factor",if_else(!is.na(is_chr),"Chr.R. factor","Others"))) ) %>% 
    select(name,type) %>% 
    mutate(is_key = if_else(type == "Others",FALSE,TRUE))
  
  
  nodes <- data.frame(type = c("TF","Co-factor","Chr.R. factor","Others")) %>% 
    left_join(nodes)
  
  
  nodes$type <- factor(nodes$type,levels = unique(nodes$type),ordered = T)
  
  
  
  
  family_levels <- c("TF","co-factor","Chr. Remodeling Factor","Others")
  
  
  #
  #nnn <- nodes %>% mutate(is_key = if_else(type == "Co-factor",TRUE,FALSE))
  
  
  
  # ---------- 5. tidygraph ----------
  graph <- tbl_graph(nodes = nodes, edges = edges, directed = FALSE)
  
  graph <- graph %N>%
    mutate(degree = centrality_degree()) %>%
    mutate(is_key  = as.logical(is_key))
  
  # ---------- 6. 绘图 ----------
  set.seed(seed)
  
  
  p <- 
    
    ggraph(graph, layout = layout_algo) +
    
    
    geom_edge_link(colour = "grey85", width = 0.15) +
    
    labs(col = "") +
    geom_node_point(aes(size   = type,  colour = type )) +
    
    # TF 标签（仅 TF 显示，颜色跟随家族）
    geom_node_text(
      aes(label = ifelse(is_key, name, ""), colour = type),
      size = 2  , repel = TRUE,
      fontface = "bold", max.overlaps = 40,
      box.padding = 0.4, min.segment.length = 0.3,
      show.legend = FALSE
    ) +
    
    scale_color_npg()+
    scale_size_manual(values = c(1,1,1,0.1),guide = "none") +
    theme_void() 
  
 # if(cl != "04"){
    p <- p +labs(subtitle =paste0("Cluster",cl)) +
      theme(legend.position =  "none")
    ggsave(p,file = paste0("../result/6.key-gene/netwok/cluster",cl,".networ.pdf"),width = 4,height = 4)
    ggsave(p,file = paste0("../result/6.key-gene/netwok/cluster",cl,".networ.png"),width = 4,height = 4)
  # } else {
  #   p<- p +
  #     theme(legend.position =  "right")
  #   ggsave(p,file = paste0("../result/6.key-gene/netwok/cluster",cl,".networ.pdf"),width = 5,height = 4)
  #   ggsave(p,file = paste0("../result/6.key-gene/netwok/cluster",cl,".networ.png"),width = 5,height = 4)  
  # }
  
 
}





score_threshold <- 0.5
re.do <- T
if(re.do){
  
  
  cl <- "07"
  message(cl)
  
  message("\n\n\n\n\n")
  file <- read_delim( paste0("../result/6.key-gene/netwok/cluster",cl,"_string_interactions_short_nodes.tsv") )
  
  
  
  # 提取需要的三列并过滤
  edges <- file %>% mutate(from = file$`#node1`,to = node2,score = combined_score) %>% 
    select(from,to,score) %>% 
    filter(score > score_threshold)
  
  
  
  # ---------- 2. 构建节点表并标记 TF ----------
  all_nodes <- unique(c(edges$from, edges$to))
  
  
  
  
  
  nodes <- data.frame(name = all_nodes) %>% 
    left_join(df.tf) %>% 
    left_join(df.cof) %>% 
    left_join(df.chr) %>% 
    mutate(type = if_else(!is.na(is_tf),"TF",if_else(!is.na(is_cof),"Co-factor",if_else(!is.na(is_chr),"Chr.R. factor","Others"))) ) %>% 
    select(name,type) %>% 
    mutate(is_key = if_else(type == "Others",FALSE,TRUE))
  
  
  nodes <- data.frame(type = c("TF","Co-factor","Chr.R. factor","Others")) %>% 
    left_join(nodes)
  
  
  nodes$type <- factor(nodes$type,levels = unique(nodes$type),ordered = T)
  
  
  
  
  family_levels <- c("TF","co-factor","Chr. Remodeling Factor","Others")
  
  
  #
  #nnn <- nodes %>% mutate(is_key = if_else(type == "Co-factor",TRUE,FALSE))
  
  
  
  # ---------- 5. tidygraph ----------
  graph <- tbl_graph(nodes = nodes, edges = edges, directed = FALSE)
  
  graph <- graph %N>%
    mutate(degree = centrality_degree()) %>%
    mutate(is_key  = as.logical(is_key))
  
  # ---------- 6. 绘图 ----------
  set.seed(seed)
  
  
  p <- 
    
    ggraph(graph, layout = layout_algo) +
    
    
    geom_edge_link(colour = "grey85", width = 0.15) +
    
    labs(col = "") +
    geom_node_point(aes(size   = type,  colour = type )) +
    
    # TF 标签（仅 TF 显示，颜色跟随家族）
    geom_node_text(
      aes(label = ifelse(is_key, name, ""), colour = type),
      size = 2  , repel = TRUE,
      fontface = "bold", max.overlaps = 40,
      box.padding = 0.4, min.segment.length = 0.3,
      show.legend = FALSE
    ) +
    
    scale_color_npg()+
    scale_size_manual(values = c(1,1,1,0.1),guide = "none") +
    theme_void() 
  
  # if(cl != "04"){
  p <- p +labs(subtitle =paste0("Cluster",cl)) +
    theme(legend.position =  "none")
  ggsave(p,file = paste0("../result/6.key-gene/netwok/cluster",cl,".networ.pdf"),width = 4,height = 4)
  ggsave(p,file = paste0("../result/6.key-gene/netwok/cluster",cl,".networ.png"),width = 4,height = 4)
  # } else {
  #   p<- p +
  #     theme(legend.position =  "right")
  #   ggsave(p,file = paste0("../result/6.key-gene/netwok/cluster",cl,".networ.pdf"),width = 5,height = 4)
  #   ggsave(p,file = paste0("../result/6.key-gene/netwok/cluster",cl,".networ.png"),width = 5,height = 4)  
  # }
  
  
}


