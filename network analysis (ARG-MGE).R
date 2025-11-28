library(readxl)
library(openxlsx)
library(tidyverse)
library(igraph)

setwd("D:/网络图-高质量")

cor_matrix <- read_excel("相关系数.xlsx") %>% 
  column_to_rownames(var = colnames(.)[1]) %>% 
  as.matrix()

p_matrix <- read_excel("p值.xlsx") %>% 
  column_to_rownames(var = colnames(.)[1]) %>% 
  as.matrix()

cat("相关系数矩阵维度:", dim(cor_matrix), "\n")
cat("p值矩阵维度:", dim(p_matrix), "\n")

if (nrow(cor_matrix) != ncol(cor_matrix)) {
  cat("检测到非方阵，将构建二分网络...\n")
  cat("行数:", nrow(cor_matrix), "列数:", ncol(cor_matrix), "\n")
  cat("行名（通常是ARGs）:", rownames(cor_matrix)[1:min(5, nrow(cor_matrix))], "...\n")
  cat("列名（通常是MGEs）:", colnames(cor_matrix)[1:min(5, ncol(cor_matrix))], "...\n")
}

create_network_from_matrices <- function(cor_matrix, p_matrix, cor_threshold = 0.1, p_threshold = 0.05) {
  
  adj_matrix <- cor_matrix
  adj_matrix[abs(cor_matrix) < cor_threshold | p_matrix > p_threshold] <- 0
  
  if (nrow(adj_matrix) == ncol(adj_matrix)) {
    diag(adj_matrix) <- 0  # 移除自连接
    net <- graph_from_adjacency_matrix(adj_matrix, mode = "undirected", weighted = TRUE)
  } else {
    
    cat("构建二分网络...\n")
    
    bipartite_adj <- matrix(0, nrow = nrow(adj_matrix) + ncol(adj_matrix), 
                            ncol = nrow(adj_matrix) + ncol(adj_matrix))
    
    row_nodes <- rownames(adj_matrix)
    col_nodes <- colnames(adj_matrix)
    all_nodes <- c(row_nodes, col_nodes)
    rownames(bipartite_adj) <- all_nodes
    colnames(bipartite_adj) <- all_nodes
    
    bipartite_adj[1:nrow(adj_matrix), (nrow(adj_matrix)+1):ncol(bipartite_adj)] <- adj_matrix
    bipartite_adj[(nrow(adj_matrix)+1):ncol(bipartite_adj), 1:nrow(adj_matrix)] <- t(adj_matrix)
    
    net <- graph_from_adjacency_matrix(bipartite_adj, mode = "undirected", weighted = TRUE)
    
    V(net)$type <- c(rep(TRUE, nrow(adj_matrix)), rep(FALSE, ncol(adj_matrix)))
  }
  
  if (ecount(net) > 0) {
    edge_weights <- numeric(ecount(net))
    edge_types <- character(ecount(net))
    
    edges <- as_edgelist(net)
    for (i in 1:ecount(net)) {
      from_node <- edges[i, 1]
      to_node <- edges[i, 2]
      
      if (nrow(cor_matrix) == ncol(cor_matrix)) {
        original_cor <- adj_matrix[from_node, to_node]
      } else {
       
        if (from_node %in% rownames(adj_matrix) && to_node %in% colnames(adj_matrix)) {
          original_cor <- adj_matrix[from_node, to_node]
        } else if (to_node %in% rownames(adj_matrix) && from_node %in% colnames(adj_matrix)) {
          original_cor <- adj_matrix[to_node, from_node]
        } else {
          original_cor <- 0
        }
      }
      
      edge_weights[i] <- original_cor
      edge_types[i] <- ifelse(original_cor > 0, "Positive", "Negative")
    }
    
    E(net)$original_weight <- edge_weights
    E(net)$correlation_type <- edge_types
  }
  
 
  isolated <- which(degree(net) == 0)
  if (length(isolated) > 0) {
    net <- delete_vertices(net, isolated)
  }
  
  return(net)
}


setup_network_attributes <- function(net, cor_matrix) {
  node_names <- V(net)$name
  
  
  identify_node_type <- function(node_name, cor_matrix) {
    if (node_name %in% rownames(cor_matrix)) {
      return("ARG")  
    } else if (node_name %in% colnames(cor_matrix)) {
      return("MGE")  
    } else {
     
      if (grepl("transposase|integrase|recombinase|IS|Tn", node_name, ignore.case = TRUE)) {
        return("MGE")
      } else if (grepl("tet|erm|bla|qnr|sul|dfr|cat", node_name, ignore.case = TRUE)) {
        return("ARG")
      } else {
        return("Unknown")
      }
    }
  }
  
  node_types <- sapply(node_names, identify_node_type, cor_matrix = cor_matrix)
  
 
  V(net)$type <- node_types
  V(net)$color <- ifelse(node_types == "ARG", "#2E8B57", 
                         ifelse(node_types == "MGE", "#4682B4", "gray50"))
  V(net)$frame.color <- V(net)$color
  V(net)$label.color <- "black"
  V(net)$label <- node_names
  
  
  degrees <- degree(net)
  if (max(degrees) > min(degrees)) {
    V(net)$size <- scales::rescale(degrees, to = c(10, 22))
    V(net)$label.cex <- scales::rescale(degrees, to = c(0.6, 1.0))
  } else {
    V(net)$size <- 15
    V(net)$label.cex <- 0.8
  }
  
 
  if (ecount(net) > 0) {
    edge_types <- E(net)$correlation_type
    
    E(net)$color <- ifelse(edge_types == "Positive", "#FF6B6B", "#6B8EFF")
    original_weights <- abs(E(net)$original_weight)
    if (max(original_weights) > min(original_weights)) {
      E(net)$width <- scales::rescale(original_weights, to = c(0.8, 2.5))
    } else {
      E(net)$width <- 1.5
    }
    
    
    E(net)$lty <- ifelse(edge_types == "Positive", "solid", "dashed")
  }
  
  return(net)
}


create_ultra_dispersed_layout <- function(net) {
  n_nodes <- vcount(net)
  
 
  n_outer <- max(5, min(15, round(n_nodes * 0.35)))
  outer_nodes <- sample(1:n_nodes, n_outer)
  inner_nodes <- setdiff(1:n_nodes, outer_nodes)
  
  layout <- matrix(0, nrow = n_nodes, ncol = 2)
  
  
  if (length(outer_nodes) > 0) {
    outer_angles <- seq(0, 2*pi, length.out = length(outer_nodes) + 1)[1:length(outer_nodes)]
    outer_radius <- 1.0
    layout[outer_nodes, 1] <- outer_radius * cos(outer_angles)
    layout[outer_nodes, 2] <- outer_radius * sin(outer_angles)
  }
  
  
  if (length(inner_nodes) > 0) {
    n_inner <- length(inner_nodes)
    
    if (n_inner <= 6) {
      inner_radius <- 0.5
      if (n_inner == 1) {
        layout[inner_nodes, 1] <- 0
        layout[inner_nodes, 2] <- 0
      } else {
        angles <- seq(0, 2*pi, length.out = n_inner + 1)[1:n_inner]
        layout[inner_nodes, 1] <- inner_radius * cos(angles)
        layout[inner_nodes, 2] <- inner_radius * sin(angles)
      }
    } else if (n_inner <= 12) {
      n_layer1 <- min(6, n_inner)
      n_layer2 <- n_inner - n_layer1
      
      angles1 <- seq(0, 2*pi, length.out = n_layer1 + 1)[1:n_layer1]
      layout[inner_nodes[1:n_layer1], 1] <- 0.6 * cos(angles1)
      layout[inner_nodes[1:n_layer1], 2] <- 0.6 * sin(angles1)
      
      if (n_layer2 > 0) {
        angles2 <- seq(0, 2*pi, length.out = n_layer2 + 1)[1:n_layer2]
        angles2 <- angles2 + pi/n_layer2
        layout[inner_nodes[(n_layer1+1):n_inner], 1] <- 0.3 * cos(angles2)
        layout[inner_nodes[(n_layer1+1):n_inner], 2] <- 0.3 * sin(angles2)
      }
    } else {
      n_layer1 <- min(8, n_inner)
      n_layer2 <- min(8, n_inner - n_layer1)
      n_layer3 <- n_inner - n_layer1 - n_layer2
      
      angles1 <- seq(0, 2*pi, length.out = n_layer1 + 1)[1:n_layer1]
      layout[inner_nodes[1:n_layer1], 1] <- 0.7 * cos(angles1)
      layout[inner_nodes[1:n_layer1], 2] <- 0.7 * sin(angles1)
      
      if (n_layer2 > 0) {
        angles2 <- seq(0, 2*pi, length.out = n_layer2 + 1)[1:n_layer2]
        angles2 <- angles2 + pi/n_layer2
        layout[inner_nodes[(n_layer1+1):(n_layer1+n_layer2)], 1] <- 0.4 * cos(angles2)
        layout[inner_nodes[(n_layer1+1):(n_layer1+n_layer2)], 2] <- 0.4 * sin(angles2)
      }
      
      if (n_layer3 > 0) {
        angles3 <- seq(0, 2*pi, length.out = n_layer3 + 1)[1:n_layer3]
        angles3 <- angles3 + pi/n_layer3/2
        layout[inner_nodes[(n_layer1+n_layer2+1):n_inner], 1] <- 0.15 * cos(angles3)
        layout[inner_nodes[(n_layer1+n_layer2+1):n_inner], 2] <- 0.15 * sin(angles3)
      }
    }
    
   
    max_iterations <- 100
    min_distance <- 0.25
    
    for (iter in 1:max_iterations) {
      moved <- FALSE
      for (i in 1:(n_inner-1)) {
        for (j in (i+1):n_inner) {
          node_i <- inner_nodes[i]
          node_j <- inner_nodes[j]
          dx <- layout[node_i, 1] - layout[node_j, 1]
          dy <- layout[node_i, 2] - layout[node_j, 2]
          distance <- sqrt(dx^2 + dy^2)
          
          if (distance < min_distance) {
            move_distance <- (min_distance - distance) / 2
            angle <- atan2(dy, dx)
            
            layout[node_i, 1] <- layout[node_i, 1] + move_distance * cos(angle)
            layout[node_i, 2] <- layout[node_i, 2] + move_distance * sin(angle)
            layout[node_j, 1] <- layout[node_j, 1] - move_distance * cos(angle)
            layout[node_j, 2] <- layout[node_j, 2] - move_distance * sin(angle)
            
            moved <- TRUE
          }
        }
      }
      
      if (!moved) break
      
      for (i in inner_nodes) {
        radius <- sqrt(layout[i, 1]^2 + layout[i, 2]^2)
        if (radius > 0.8) {
          scale_factor <- 0.8 / radius
          layout[i, 1] <- layout[i, 1] * scale_factor
          layout[i, 2] <- layout[i, 2] * scale_factor
        }
      }
    }
    
    for (i in inner_nodes) {
      layout[i, 1] <- layout[i, 1] + runif(1, -0.05, 0.05)
      layout[i, 2] <- layout[i, 2] + runif(1, -0.05, 0.05)
    }
  }
  
  return(layout)
}


calculate_network_stats <- function(net) {
  if (is.null(net) || vcount(net) == 0) return(NULL)
  
  stats <- list(
    nodes = vcount(net),
    edges = ecount(net),
    density = edge_density(net),
    average_degree = mean(degree(net)),
    transitivity = transitivity(net, type = "global")
  )
  
  return(stats)
}


plot_ultra_dispersed_network_pdf <- function(net, title = "Co-abundance Network", filename = "network.pdf") {
  if (is.null(net) || vcount(net) == 0) {
    cat("无法绘制网络：没有节点\n")
    return(NULL)
  }
  
  cat("绘制超分散混合圆形网络图，节点数:", vcount(net), "边数:", ecount(net), "\n")
  
  pdf(filename, width = 14, height = 12)
  
  layout <- create_ultra_dispersed_layout(net)
  
  par(mar = c(0, 0, 3, 0), bg = "white", family = "sans")
  
  plot(net,
       layout = layout,
       main = title,
       vertex.label.family = "sans",
       vertex.shape = "circle",
       vertex.frame.width = 1,
       edge.curved = 0.15,
       edge.arrow.size = 0,
       rescale = TRUE,
       xlim = c(-1.3, 1.3),
       ylim = c(-1.3, 1.3))
  

  legend("topright",
         legend = c("Antibiotic Resistance Genes (ARGs)",
                    "Mobile Genetic Elements (MGEs)",
                    "Positive Correlation", 
                    "Negative Correlation"),
         pch = c(21, 21, NA, NA),
         pt.bg = c("#2E8B57", "#4682B4", NA, NA),
         col = c("#2E8B57", "#4682B4", "#FF6B6B", "#6B8EFF"),
         lty = c(NA, NA, "solid", "dashed"),  # 正相关实线，负相关虚线
         lwd = c(NA, NA, 2, 2),
         pt.cex = 1.8,
         cex = 0.8,
         bty = "n",
         bg = "white",
         box.lwd = 0.5)
  
  stats <- calculate_network_stats(net)
  if (!is.null(stats)) {
    stats_text <- c(
      paste("Total Nodes:", stats$nodes),
      paste("ARGs:", sum(V(net)$type == "ARG")),
      paste("MGEs:", sum(V(net)$type == "MGE")),
      paste("Edges:", stats$edges),
      paste("Network Density:", round(stats$density, 3))
    )
    
    legend("topleft",
           legend = stats_text,
           cex = 0.75,
           bty = "n",
           text.col = "darkgray")
  }
  
  text(0, -1.45, "Ultra-Dispersed Layout: Maximum node separation in inner circle", 
       cex = 0.7, col = "gray40")
  
  dev.off()
  cat("已保存:", filename, "\n")
}


cat("开始网络分析（基于相关系数和p值矩阵）...\n")


thresholds <- c(0.05, 0.08, 0.1, 0.15, 0.2)
successful_net <- NULL

for (thresh in thresholds) {
  cat("\n尝试相关性阈值:", thresh, "\n")
  

  net <- create_network_from_matrices(cor_matrix, p_matrix, cor_threshold = thresh, p_threshold = 0.05)
  
  if (!is.null(net) && vcount(net) > 0) {
    cat("成功创建网络，节点数:", vcount(net), "边数:", ecount(net), "\n")
    
  
    net <- setup_network_attributes(net, cor_matrix)
    

    plot_ultra_dispersed_network_pdf(net, 
                                     paste("Co-occurrence Network\n(|r| >", thresh, ", p < 0.05)"),
                                     paste0("Network_From_Matrices_r", thresh, ".pdf"))
    
    successful_net <- net
    

    if (vcount(net) >= 8 && vcount(net) <= 40) {
      cat("找到合适的网络规模\n")
      break
    }
  } else {
    cat("阈值", thresh, "无法形成网络\n")
  }
}


if (!is.null(successful_net)) {
  nodes_df <- data.frame(
    Gene = V(successful_net)$name,
    Type = V(successful_net)$type,
    Degree = degree(successful_net)
  )
  
  edges_df <- as_data_frame(successful_net, what = "edges")
  if (nrow(edges_df) > 0) {
    edges_df <- edges_df %>%
      mutate(
        Original_Correlation = E(successful_net)$original_weight,
        Correlation_Type = E(successful_net)$correlation_type,
        Abs_Correlation = abs(Original_Correlation)
      ) %>%
      select(from, to, Original_Correlation, Correlation_Type, Abs_Correlation)
  }
  
  write.xlsx(list(Nodes = nodes_df, Edges = edges_df), "Network_From_Matrices_Data.xlsx")
  cat("已保存网络数据\n")
  
  cat("\n=== 网络分析结果 ===\n")
  cat("总节点数:", vcount(successful_net), "\n")
  cat("ARG数量:", sum(V(successful_net)$type == "ARG"), "\n")
  cat("MGE数量:", sum(V(successful_net)$type == "MGE"), "\n")
  cat("边数量:", ecount(successful_net), "\n")
  
  cat("\n前10个连接最多的基因:\n")
  top_genes <- nodes_df %>% arrange(desc(Degree)) %>% head(10)
  print(top_genes)
  
} else {
  cat("\n未能成功生成网络\n")
}

cat("\n=== 分析完成 ===\n")