suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# 1. 读取无截断定稿大表与元数据
df_all  <- as.data.frame(fread("01data/master_all_withLD.tsv"))
meta_dt <- as.data.frame(fread("01data/gene_cpg_meta.tsv"))

GTF_FULL <- "/data2/projects/bioinfo/yjiang/database/gencode/hg38/gencode.v35.annotation.gtf.gz"
if (file.exists("tmp/gtf_sub.gtf")) {
  gtf <- as.data.frame(fread("tmp/gtf_sub.gtf", header = FALSE))
} else {
  gtf <- as.data.frame(fread(
    cmd = sprintf("zcat %s | awk -F'\\t' '$1 ~ /^chr(11|16|17)$/ && ($3==\"gene\" || $3==\"exon\")'", GTF_FULL),
    header = FALSE
  ))
}
colnames(gtf) <- c("chr", "src", "type", "start", "end", "score", "strand", "frame", "attr")
gtf$gene_name <- sub('.*gene_name "([^"]+)".*', "\\1", gtf$attr)
gtf$gene_type <- sub('.*gene_type "([^"]+)".*', "\\1", gtf$attr)

dir.create("02figure", showWarnings = FALSE, recursive = TRUE)

for (m_idx in seq_len(nrow(meta_dt))) {
  target_gene <- meta_dt$nearest_gene[m_idx]
  target_cpg  <- meta_dt$CpG[m_idx]
  target_chr  <- meta_dt$chr[m_idx]
  cpg_pos     <- as.numeric(meta_dt$Pos_hg38[m_idx])
  eas_pph4    <- as.numeric(meta_dt$EAS_pph4[m_idx])
  eur_pph4    <- as.numeric(meta_dt$EUR_pph4[m_idx])

  # 2. 锁定目标基因与窗口
  df_gene_raw <- subset(df_all, nearest_gene == target_gene)
  bounds      <- as.numeric(trimws(strsplit(df_gene_raw$X_axis_range[1], "~")[[1]]))
  plot_xmin   <- bounds[1]
  plot_xmax   <- bounds[2]

  df_all_sub <- subset(
    df_gene_raw,
    as.numeric(pos) >= plot_xmin & as.numeric(pos) <= plot_xmax
  )
  df_all_sub$pos                <- as.numeric(df_all_sub$pos)
  df_all_sub$neglog10P_outcome  <- as.numeric(df_all_sub$neglog10P_outcome)
  df_all_sub$neglog10P_exposure <- as.numeric(df_all_sub$neglog10P_exposure)
  df_all_sub$r2                 <- as.numeric(df_all_sub$r2)

  df_gwas     <- subset(df_all_sub, pop == "EAS")
  df_mqtl1    <- subset(df_all_sub, pop == "EAS")
  df_gwas_eur <- subset(df_all_sub, pop == "EUR")
  df_mqtl_eur <- subset(df_all_sub, pop == "EUR")

  eur_platform <- unique(df_mqtl_eur$platform)[1]

  # 3. 自动获取各群体 Lead SNP
  get_lead_info <- function(df_pop, df_ref_all) {
    idx <- which.max(df_pop$neglog10P_outcome)
    l_pos <- df_pop$pos[idx]
    l_id  <- as.character(df_pop$SNP_id[idx])
    if (is.na(l_id) || !grepl("^rs", l_id)) {
      alt <- unique(na.omit(df_ref_all$SNP_id[df_ref_all$pos == l_pos & grepl("^rs", df_ref_all$SNP_id)]))
      if (length(alt) > 0) l_id <- alt[1]
    }
    list(pos = l_pos, rsid = l_id)
  }

  eas_lead <- get_lead_info(df_gwas, df_all_sub)
  eur_lead <- get_lead_info(df_gwas_eur, df_all_sub)

  # 4. 提取基因与外显子轨道（适中占宽估算与水平间隔）
  genes_raw <- subset(
    gtf,
    chr == target_chr &
      type == "gene" &
      gene_type == "protein_coding" &
      end >= plot_xmin &
      start <= plot_xmax
  )
  genes_raw <- genes_raw[!duplicated(genes_raw$gene_name), ]
  genes_raw$plot_start <- pmax(genes_raw$start, plot_xmin)
  genes_raw$plot_end   <- pmin(genes_raw$end, plot_xmax)
  genes_raw$label_text <- ifelse(
    genes_raw$strand == "+",
    paste0(genes_raw$gene_name, " \u2192"),
    paste0("\u2190 ", genes_raw$gene_name)
  )
  genes_raw <- genes_raw[order(genes_raw$plot_start), ]

  genes_raw$label_x <- (genes_raw$plot_start + genes_raw$plot_end) / 2
  half_w <- nchar(genes_raw$label_text) * 8500
  genes_raw$label_x <- pmin(pmax(genes_raw$label_x, plot_xmin + half_w), plot_xmax - half_w)

  # 计算每个基因在图上的真实视觉左右边界（线段与居中文字的并集）
  genes_raw$vis_left  <- pmin(genes_raw$plot_start, genes_raw$label_x - half_w)
  genes_raw$vis_right <- pmax(genes_raw$plot_end,   genes_raw$label_x + half_w)

  pad <- 18000
  genes_raw$y_pos <- NA_integer_
  row_ends <- numeric(0)
  for (i in seq_len(nrow(genes_raw))) {
    placed <- FALSE
    for (r in seq_along(row_ends)) {
      if (genes_raw$vis_left[i] >= row_ends[r] + pad) {
        genes_raw$y_pos[i] <- r
        row_ends[r] <- genes_raw$vis_right[i]
        placed <- TRUE
        break
      }
    }
    if (!placed) {
      row_ends <- c(row_ends, genes_raw$vis_right[i])
      genes_raw$y_pos[i] <- length(row_ends)
    }
  }

  n_gene_rows <- length(row_ends)
  row_step <- 1.05
  genes_raw$y_pos <- -genes_raw$y_pos * row_step

  exons_raw <- subset(
    gtf,
    chr == target_chr &
      type == "exon" &
      gene_name %in% genes_raw$gene_name &
      end >= plot_xmin &
      start <= plot_xmax
  )
  exons_raw$start <- pmax(exons_raw$start, plot_xmin)
  exons_raw$end   <- pmin(exons_raw$end, plot_xmax)
  exons_raw <- merge(exons_raw, genes_raw[, c("gene_name", "y_pos")], by = "gene_name", all.x = TRUE)

  genes_raw$line_color <- ifelse(genes_raw$gene_name == target_gene, "#D73027", "#1A52A0")
  exons_raw$fill_color <- ifelse(exons_raw$gene_name == target_gene, "#D73027", "#1A52A0")
  genes_raw$text_color <- ifelse(genes_raw$gene_name == target_gene, "#D73027", "black")

  # 灰色底纹区间
  t_row <- subset(genes_raw, gene_name == target_gene)
  if (nrow(t_row) > 0) {
    shade_start <- min(t_row$plot_start[1], cpg_pos)
    shade_end   <- max(t_row$plot_end[1], cpg_pos)
  } else {
    shade_start <- cpg_pos - 10000
    shade_end   <- cpg_pos + 10000
  }
  right_margin <- 38

  # 5. 散点面板基础主题
  my_theme <- ggplot2::theme_bw() + ggplot2::theme(
    text = ggplot2::element_text(family = "Arial", face = "plain", size = 18),
    axis.text = ggplot2::element_text(family = "Arial", size = 16, face = "plain", color = "black"),
    axis.title.y = ggplot2::element_text(family = "Arial", size = 20, face = "plain"),
    panel.grid = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(color = NA, fill = NA),
    panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
    plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
    axis.line.x = ggplot2::element_blank(),
    axis.line.y = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(t = 0, r = right_margin, b = 0, l = 10),
    legend.position = "none",
    axis.title.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_blank()
  )

  # 自适应 Lead SNP 标签定位函数
  find_best_lead_label <- function(df_pts, y_col, lead_pos, lead_y, lead_rsid, xmin, xmax) {
    x_span <- xmax - xmin
    y_max_raw <- max(c(df_pts[[y_col]], lead_y, 1), na.rm = TRUE)
    y_top <- y_max_raw * 1.14
    y_span <- y_top

    px <- (df_pts$pos - xmin) / x_span
    py <- df_pts[[y_col]] / y_span

    lx <- (lead_pos - xmin) / x_span
    ly <- lead_y / y_span

    box_w <- max(0.105, nchar(lead_rsid) * 0.015)
    box_h <- 0.090

    dx_list <- c(-0.018, 0.018, -0.028, 0.028, -0.045, 0.045, -0.075, 0.075, -0.115, 0.115, -0.165, 0.165)
    dy_list <- c(0.00, 0.07, 0.14, 0.22, -0.06, 0.30, 0.38)

    best_score <- -Inf
    best_cand <- list(x_text = lead_pos - 22000, y_text = lead_y, hjust = 1,
                      x_seg1 = lead_pos - 18000, x_seg2 = lead_pos - 5000)

    for (dy in dy_list) {
      for (dx in dx_list) {
        cy <- ly + dy
        if (cy - box_h / 2 < 0.04 || cy + box_h / 2 > 0.96) next

        if (dx < 0) {
          x_right <- lx + dx
          x_left  <- x_right - box_w
          if (x_left < 0.015) next
          if (x_right > 0.64 && (cy + box_h / 2) > 0.72) next
          x_anchor <- x_right
          hjust_v  <- 1
          seg_end_norm <- x_right + 0.004
          seg_st_norm  <- lx - 0.005
        } else {
          x_left  <- lx + dx
          x_right <- x_left + box_w
          if (x_right > 0.985) next
          if (x_right > 0.64 && (cy + box_h / 2) > 0.72) next
          x_anchor <- x_left
          hjust_v  <- 0
          seg_end_norm <- x_left - 0.004
          seg_st_norm  <- lx + 0.005
        }

        pad_x <- 0.010
        pad_y <- 0.016
        dx_pt <- pmax(0, pmax((x_left - pad_x) - px, px - (x_right + pad_x)))
        dy_pt <- pmax(0, pmax((cy - box_h / 2 - pad_y) - py, py - (cy + box_h / 2 + pad_y)))
        dist_sq <- dx_pt^2 + dy_pt^2
        min_dist <- sqrt(min(dist_sq, na.rm = TRUE))
        n_inside <- sum(dist_sq == 0, na.rm = TRUE)

        move_pen <- abs(dx) * 0.65 + abs(dy) * 0.45 + (if (dy < 0) 0.08 else 0)
        score <- (if (n_inside == 0) 10 else -n_inside * 5) + min(min_dist, 0.03) * 12 - move_pen

        if (score > best_score) {
          best_score <- score
          best_cand <- list(
            x_text = xmin + x_anchor * x_span,
            y_text = cy * y_span,
            hjust  = hjust_v,
            x_seg1 = xmin + seg_st_norm * x_span,
            x_seg2 = xmin + seg_end_norm * x_span
          )
        }
      }
    }
    best_cand
  }

  # 6. 散点面板绘制函数
  plot_panel <- function(df, y_col, title, lead_info, pph4 = NULL) {
    df$r2_cat <- as.character(cut(
      df$r2,
      breaks = c(-0.001, 0.2, 0.4, 0.6, 0.8, 1.0001),
      labels = c("0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0")
    ))

    lead_pos  <- lead_info$pos
    lead_rsid <- lead_info$rsid
    lead_idx  <- which.min(abs(df$pos - lead_pos))
    lead_y    <- df[[y_col]][lead_idx]

    lbl <- find_best_lead_label(df, y_col, lead_pos, lead_y, lead_rsid, plot_xmin, plot_xmax)

    p <- ggplot(df, aes(x = pos, y = .data[[y_col]])) +
      annotate("rect", xmin = shade_start, xmax = shade_end, ymin = -Inf, ymax = Inf, fill = "grey88", alpha = 0.65) +
      geom_point(data = subset(df, is.na(r2_cat)),       color = "#B0B0B0", size = 2, na.rm = TRUE) +
      geom_point(data = subset(df, r2_cat == "0.0-0.2"), color = "#1A52A0", size = 2, na.rm = TRUE) +
      geom_point(data = subset(df, r2_cat == "0.2-0.4"), color = "#00BFC4", size = 2, na.rm = TRUE) +
      geom_point(data = subset(df, r2_cat == "0.4-0.6"), color = "#00BA38", size = 2, na.rm = TRUE) +
      geom_point(data = subset(df, r2_cat == "0.6-0.8"), color = "#F8766D", size = 2, na.rm = TRUE) +
      geom_point(data = subset(df, r2_cat == "0.8-1.0"), color = "#D73027", size = 2, na.rm = TRUE) +
      geom_vline(xintercept = lead_pos, linetype = "dashed", color = "grey45", linewidth = 0.9) +
      geom_point(data = df[lead_idx, , drop = FALSE], shape = 18, color = "purple", size = 4.2) +
      annotate(
        "segment",
        x = lbl$x_seg1, xend = lbl$x_seg2,
        y = lead_y, yend = lbl$y_text,
        linetype = "dashed", linewidth = 0.55, color = "grey45"
      ) +
      annotate("text", x = lbl$x_text, y = lbl$y_text, label = lead_rsid, family = "Arial", size = 5, hjust = lbl$hjust, color = "black") +
      annotate("text", x = Inf, y = Inf, label = title, family = "Arial", hjust = 1.04, vjust = 0.85, fontface = "bold", size = 5.8) +
      annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf, color = "black", linewidth = 1.1) +
      annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf, color = "black", linewidth = 1.1) +
      labs(y = bquote(-log[10](italic(P)))) +
      my_theme +
      scale_y_continuous(expand = expansion(mult = c(0.03, 0.14))) +
      scale_x_continuous(limits = c(plot_xmin, plot_xmax), expand = expansion(mult = c(0.01, 0.01))) +
      coord_cartesian(clip = "off")

    if (!is.null(pph4)) {
      p <- p + annotate(
        "text",
        x = Inf, y = Inf,
        label = sprintf("PP[H4] == %.2f", pph4),
        parse = TRUE, family = "Arial",
        hjust = 1.04, vjust = 2.45, size = 5.5
      )
    }
    p
  }

  p1 <- plot_panel(df_gwas,     "neglog10P_outcome",  "Asthma GWAS (BBJ)",                        eas_lead)
  p2 <- plot_panel(df_mqtl1,    "neglog10P_exposure", sprintf("CMQTL (%s)", target_cpg),          eas_lead, pph4 = eas_pph4)
  p3 <- plot_panel(df_gwas_eur, "neglog10P_outcome",  "Asthma GWAS (GBMI)",                       eur_lead)
  p4 <- plot_panel(df_mqtl_eur, "neglog10P_exposure", sprintf("%s (%s)", eur_platform, target_cpg), eur_lead, pph4 = eur_pph4)

  # 7. 层间过渡层
  make_gap <- function(vline_pos = NULL, draw_left_axis = FALSE) {
    g <- ggplot() +
      annotate("rect", xmin = shade_start, xmax = shade_end, ymin = 0, ymax = 0.97, fill = "grey88", alpha = 0.65) +
      scale_x_continuous(limits = c(plot_xmin, plot_xmax), expand = expansion(mult = c(0.01, 0.01))) +
      scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::theme_void() + ggplot2::theme(
        plot.margin = ggplot2::margin(t = 0, r = right_margin, b = 0, l = 10),
        panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
        plot.background = ggplot2::element_rect(fill = "transparent", color = NA)
      ) +
      coord_cartesian(clip = "off")
    if (!is.null(vline_pos)) {
      g <- g + annotate("segment", x = vline_pos, xend = vline_pos, y = 0, yend = 0.97, linetype = "dashed", color = "grey45", linewidth = 0.9)
    }
    if (draw_left_axis) {
      g <- g + annotate("segment", x = -Inf, xend = -Inf, y = 0, yend = 1, color = "black", linewidth = 1.1)
    }
    g
  }

  gap_eas     <- make_gap(eas_lead$pos, draw_left_axis = TRUE)
  spacer_mid  <- make_gap(NULL,         draw_left_axis = FALSE)
  gap_eur     <- make_gap(eur_lead$pos, draw_left_axis = TRUE)
  spacer_gene <- make_gap(NULL,         draw_left_axis = FALSE)

  # 8. 底部基因轨道
  y_top_gene <- -0.35
  y_bot_gene <- min(genes_raw$y_pos) - 0.42
  chr_num_label <- sub("^chr", "", target_chr)
  x_breaks <- seq(ceiling(plot_xmin / 0.25e6) * 0.25e6, floor(plot_xmax / 0.25e6) * 0.25e6, by = 0.25e6)

  p5 <- ggplot() +
    annotate("rect", xmin = shade_start, xmax = shade_end, ymin = -Inf, ymax = Inf, fill = "grey88", alpha = 0.65) +
    geom_segment(
      data = genes_raw,
      aes(x = plot_start, xend = plot_end, y = y_pos, yend = y_pos),
      color = genes_raw$line_color, linewidth = 0.8
    ) +
    geom_rect(
      data = exons_raw,
      aes(xmin = start, xmax = end, ymin = y_pos - 0.15, ymax = y_pos + 0.15),
      fill = exons_raw$fill_color
    ) +
    geom_text(
      data = genes_raw,
      aes(x = label_x, y = y_pos + 0.42, label = label_text),
      color = genes_raw$text_color, family = "Arial", fontface = "italic", size = 3.7
    ) +
    annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf, color = "black", linewidth = 1.1) +
    scale_x_continuous(
      limits = c(plot_xmin, plot_xmax),
      expand = expansion(mult = c(0.01, 0.01)),
      breaks = x_breaks,
      labels = function(x) sprintf("%.2f", x / 1e6)
    ) +
    scale_y_continuous(limits = c(y_bot_gene, y_top_gene), expand = c(0, 0)) +
    labs(x = sprintf("Chromosome %s (Mb)", chr_num_label), y = NULL) +
    ggplot2::theme_minimal() + ggplot2::theme(
      text = ggplot2::element_text(family = "Arial"),
      panel.grid = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(t = 0, r = right_margin, b = 8, l = 10),
      axis.text.x = ggplot2::element_text(family = "Arial", size = 16, color = "black", margin = margin(t = 5)),
      axis.title.x = ggplot2::element_text(family = "Arial", size = 18, color = "black", margin = margin(t = 8)),
      axis.line.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_line(color = "black", linewidth = 0.75),
      axis.ticks.length.x = unit(0.18, "cm")
    ) +
    coord_cartesian(clip = "off")

  # 9. 最顶部独立 r2 图例面板
  w_box <- 0.55
  rects <- data.frame(
    xmin = (0:4) * w_box,
    xmax = (1:5) * w_box,
    ymin = 0, ymax = 0.14,
    fill = c("#1A52A0", "#00BFC4", "#00BA38", "#F8766D", "#D73027")
  )
  labels <- data.frame(
    x = (0:5) * w_box,
    y = -0.10,
    text = c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0")
  )

  p_leg <- ggplot() +
    geom_rect(data = rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill), color = NA) +
    scale_fill_identity() +
    geom_text(data = labels, aes(x = x, y = y, label = text), size = 4.6, family = "Arial", color = "black") +
    annotate("text", x = -0.35, y = 0.07, label = expression(italic(r)^2), size = 6.2, family = "Arial", parse = TRUE) +
    coord_cartesian(xlim = c(-2.2, 5 * w_box + 2.2), ylim = c(-0.22, 0.20), clip = "off") +
    ggplot2::theme_void() + ggplot2::theme(
      plot.margin = ggplot2::margin(t = 6, r = right_margin, b = 2, l = 10),
      panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA)
    )

  # 10. 拼图
  gene_panel_height <- max(0.62, n_gene_rows * 0.105)
  final_plot <- (p_leg / p1 / gap_eas / p2 / spacer_mid / p3 / gap_eur / p4 / spacer_gene / p5) +
    plot_layout(heights = c(0.22, 1, 0.07, 1, 0.16, 1, 0.07, 1, 0.03, gene_panel_height))

  out_pdf <- sprintf("02figure/LocusZoom_%s.pdf", target_gene)
  out_png <- sprintf("02figure/LocusZoom_%s.png", target_gene)

  ggsave(out_pdf, final_plot, width = 8, height = 12.2, device = cairo_pdf)
  ggsave(out_png, final_plot, width = 8, height = 12.2, dpi = 300)
  cat(sprintf("DONE: %s & %s\n", out_pdf, out_png))
}
