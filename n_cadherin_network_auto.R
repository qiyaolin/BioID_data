# =============================================================================
# N-Cadherin Network Visualization - Optimized Automated Workflow
# =============================================================================
# 完全自动化流程，恢复专业美观度，解决区域间空白问题

library(tidyverse)
library(tidygraph)
library(ggraph)
library(ggforce)
library(ggrepel)
library(RColorBrewer)

# --- 1. 加载并清理数据 ---
nodes_df <- readr::read_csv("n_cad_nodes.csv") %>%
  dplyr::mutate(
    name = Gene,
    node_type = "gene"
  )

edges_df <- readr::read_tsv("string_interactions_short.tsv") %>%
  dplyr::transmute(from = `#node1`, to = node2, score = combined_score) %>%
  dplyr::filter(from %in% nodes_df$name & to %in% nodes_df$name) %>%
  dplyr::mutate(
    edge_type = "string",
    weight = score
  )

# --- 2. 构建增强型图结构 ---
group_nodes <- nodes_df %>%
  dplyr::distinct(Region) %>%
  dplyr::transmute(
    name = paste0("grp__", Region),
    Gene = name,
    Region = Region,
    Score = NA_real_,
    node_type = "group"
  )

# 【关键优化1】大幅提升锚点强度，减少区域间空白
anchor_strength <- 200  # 从 100 提升到 200
anchor_edges <- nodes_df %>%
  dplyr::transmute(
    from = name,
    to = paste0("grp__", Region),
    score = anchor_strength,
    edge_type = "anchor",
    weight = anchor_strength
  )

nodes_aug <- dplyr::bind_rows(nodes_df, group_nodes)

# 【关键】添加区域间吸引边 - 让不同 Region 互相拉近，减少空白
region_names <- unique(nodes_df$Region)
inter_region_edges <- expand.grid(
  from = paste0("grp__", region_names),
  to = paste0("grp__", region_names),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(from < to) %>%  # 避免重复和自环
  dplyr::mutate(
    score = 60,  # 区域间吸引力
    edge_type = "inter_region",
    weight = 60
  )

edges_aug <- dplyr::bind_rows(edges_df, anchor_edges, inter_region_edges)

graph_aug <- tidygraph::tbl_graph(
  nodes = nodes_aug,
  edges = edges_aug,
  directed = FALSE,
  node_key = "name"
)

# --- 3. 计算布局 ---
set.seed(42)
lay <- ggraph::create_layout(graph_aug, layout = "fr", weights = weight, niter = 5000)

# --- 4. 后处理优化 ---
# 【关键优化2】扩散因子 - 让节点向外扩散到 hull 边缘
expansion_factor <- 1.3  # >1 表示向外扩散

lay_optimized <- lay %>%
  dplyr::group_by(Region) %>%
  dplyr::mutate(
    center_x = mean(x[node_type == "gene"], na.rm = TRUE),
    center_y = mean(y[node_type == "gene"], na.rm = TRUE),
    # 向外扩散，让节点分布在边缘
    x = ifelse(node_type == "gene", center_x + (x - center_x) * expansion_factor, x),
    y = ifelse(node_type == "gene", center_y + (y - center_y) * expansion_factor, y)
  ) %>%
  dplyr::ungroup()

# 【关键优化3】全局缩放，大幅减少整体空白
# 将所有坐标归一化并压缩
lay_optimized <- lay_optimized %>%
  dplyr::mutate(
    x = (x - mean(x)) * 0.45,  # 整体向中心收缩 55%
    y = (y - mean(y)) * 0.45
  )

lay_genes <- lay_optimized %>% dplyr::filter(node_type == "gene")

# --- 5. 创建绑图用图结构 ---
nodes_plot <- nodes_df
edges_plot <- edges_df

graph_plot <- tidygraph::tbl_graph(
  nodes = nodes_plot,
  edges = edges_plot,
  directed = FALSE,
  node_key = "name"
)

lay_plot <- ggraph::create_layout(graph_plot, layout = "manual", 
                                   x = lay_genes$x[match(nodes_plot$name, lay_genes$name)],
                                   y = lay_genes$y[match(nodes_plot$name, lay_genes$name)])

# --- 6. 配色方案 (恢复原始 Set3 调色板) ---
n_regions <- length(unique(lay_genes$Region))
if(n_regions <= 12) {
  region_colors <- RColorBrewer::brewer.pal(max(3, n_regions), "Set3")[1:n_regions]
} else {
  region_colors <- colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(n_regions)
}
names(region_colors) <- unique(lay_genes$Region)

# --- 7. 创建最终图形 (恢复原始专业风格) ---
final_plot <- ggraph(lay_plot) +
  
  # 【Hull 分区 - 无标签，节省空间】
  ggforce::geom_mark_hull(
    data = lay_genes,
    aes(x = x, y = y, group = Region, fill = Region),  # 移除 label
    concavity = 4,
    expand = unit(4, "mm"),    # 稍微减小，使 hull 更贴合节点
    alpha = 0.15,
    linetype = "dashed",
    color = NA,
    show.legend = FALSE
  ) +
  
  # 【恢复原始边样式】
  geom_edge_link(
    aes(width = score),
    color = "grey85",          # 原始颜色
    alpha = 0.6                # 原始透明度
  ) +
  scale_edge_width_continuous(range = c(0.3, 2), guide = "none") +
  
  # 【恢复原始节点样式】
  # 【节点 - 缩小尺寸与区域协调】
  geom_node_point(
    aes(color = Region, size = Score)
  ) +
  scale_size_continuous(range = c(2, 6)) +  # 缩小节点，与区域更协调
  
  # 【恢复原始标签样式】
  geom_node_text(
    aes(label = Gene),
    repel = TRUE,
    size = 3,                  # 原始字号
    max.overlaps = 50
  ) +
  
  # 【恢复原始配色】
  scale_fill_brewer(palette = "Set3") +
  scale_color_brewer(palette = "Set3") +
  
  # 【恢复原始主题】
  theme_void() +
  theme(
    # 图例字号设置 - 按参考图调整
    legend.title = element_text(size = 9, face = "bold"),   # 图例标题
    legend.text = element_text(size = 7),                   # 图例文字
    legend.key.size = unit(0.5, "lines"),                   # 图例符号大小
    legend.spacing.y = unit(0.1, "lines")                   # 图例项间距
  ) +
  coord_cartesian(clip = "off") +  # 允许标签超出绘图区
  
  # 图例设置
  guides(
    fill = "none",
    color = guide_legend(title = "Region", override.aes = list(size = 2)),
    size = guide_legend(title = "Score")
  )

# --- 8. 保存 ---
ggsave("N_cadherin_Network_Auto.pdf", final_plot, width = 12, height = 10)
ggsave("N_cadherin_Network_Auto.png", final_plot, width = 12, height = 10, dpi = 300)

message("✓ 优化版图形已保存")
print(final_plot)
