# QQPlot function

plot_qqplots <- function(ref, models_list, complete_path,
                         title, colors_plot, x_lim, y_lim) {
  
  symbols_base <- c(19, 17, 15, 18, 16)
  n_models <- length(models_list)
  
  symbols_plot <- rep_len(symbols_base, n_models)
  colors_plot  <- rep_len(colors_plot, n_models)
  
  pdf(file = complete_path, width = 7, height = 5)
  on.exit(dev.off(), add = TRUE)
  
  qqplot(ref, models_list[[1]], col = colors_plot[1], pch = symbols_plot[1],
         xlim = x_lim, ylim = y_lim, cex = 0.7,
         xlab = "Reference Quantiles", ylab = "Model Quantiles", 
         cex.lab = 1.7, cex.axis = 1.7, main = title, cex.main = 2)
  
  if (n_models > 1) {
    for (i in 2:n_models) {
      qq_dati <- qqplot(ref, models_list[[i]], plot.it = FALSE)
      points(qq_dati$x, qq_dati$y, col = colors_plot[i], pch = symbols_plot[i], cex = 0.7)
    }
  }
  
  # Reference line
  abline(0, 1, col = "black", lty = 2, lwd = 2)
  
  # Legend
  model_names <- names(models_list)
  if (is.null(model_names)) model_names <- paste("Model", 1:n_models)
  
  legend("topleft", 
         legend = model_names, 
         col = colors_plot, 
         pch = symbols_plot,
         cex = 1,
         bty = "n")
}

# Plot exceedances function

plot_cond_ecdf <- function(exc_data, u_ref, prob, col, lwd, lty = 1, add = FALSE, xlim = NULL, ...) {
  exc_clean <- as.numeric(exc_data)
  exc_clean <- exc_clean[!is.na(exc_clean)]
  
  if (length(exc_clean) == 0) {
    warning("exc_data is empty or contains only NAs. Skipping plot.")
    return(invisible(NULL))
  }
  
  exc_sorted <- sort(exc_clean)
  x_vals <- exc_sorted + u_ref
  fn_ecdf <- ecdf(exc_sorted)
  y_vals <- prob + (1 - prob) * fn_ecdf(exc_sorted)
  
  if (!add) {
    plot(x_vals, y_vals, type = "s", col = col, lwd = lwd, lty = lty,
         xlim = xlim, ylim = c(prob, 1), ...)
  } else {
    lines(x_vals, y_vals, type = "s", col = col, lwd = lwd, lty = lty)
  }
}