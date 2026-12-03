lines <- readLines("run_all_perfect.R")

start_idx <- grep("^  pad <- ", lines)[1]
end_idx   <- grep("^  exons_raw <- subset\\(", lines)[1] - 1

new_block <- c(
  '  genes_raw$label_x <- (genes_raw$plot_start + genes_raw$plot_end) / 2',
  '  half_w <- nchar(genes_raw$label_text) * 8500',
  '  genes_raw$label_x <- pmin(pmax(genes_raw$label_x, plot_xmin + half_w), plot_xmax - half_w)',
  '',
  '  # 计算每个基因在图上的真实视觉左右边界（线段与居中文字的并集）',
  '  genes_raw$vis_left  <- pmin(genes_raw$plot_start, genes_raw$label_x - half_w)',
  '  genes_raw$vis_right <- pmax(genes_raw$plot_end,   genes_raw$label_x + half_w)',
  '',
  '  pad <- 18000',
  '  genes_raw$y_pos <- NA_integer_',
  '  row_ends <- numeric(0)',
  '  for (i in seq_len(nrow(genes_raw))) {',
  '    placed <- FALSE',
  '    for (r in seq_along(row_ends)) {',
  '      if (genes_raw$vis_left[i] >= row_ends[r] + pad) {',
  '        genes_raw$y_pos[i] <- r',
  '        row_ends[r] <- genes_raw$vis_right[i]',
  '        placed <- TRUE',
  '        break',
  '      }',
  '    }',
  '    if (!placed) {',
  '      row_ends <- c(row_ends, genes_raw$vis_right[i])',
  '      genes_raw$y_pos[i] <- length(row_ends)',
  '    }',
  '  }',
  '',
  '  n_gene_rows <- length(row_ends)',
  '  row_step <- 1.05',
  '  genes_raw$y_pos <- -genes_raw$y_pos * row_step',
  ''
)

updated <- c(lines[1:(start_idx - 1)], new_block, lines[(end_idx + 1):length(lines)])
writeLines(updated, "run_all_perfect.R")
cat("Updated gene track layout logic successfully!\n")
