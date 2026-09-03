rescale = function(x,a,b,c,d){c + (x-a)/(b-a)*(d-c)}

###############################
image_k <- function(Theta, labels = NULL) {
  P <- cov2cor(Theta)
  P <- -P
  diag(P) <- 0
  colnames(P) <- labels
  rownames(P) <- labels
  
  # Plot
  P <- sign(P) * sqrt(abs(P))
  p <- ggcorrplot(
    P,
    type = "full",
    lab = FALSE,
    show.diag = TRUE,
    colors = c("red", "white", "blue"),
    outline.col = "white"
  ) +
    scale_y_discrete(limits = rev(colnames(P))) +
    labs(x = "", y = "") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    guides(
      fill = guide_colorbar(
        barheight = unit(4.5, "inches"),
        barwidth = unit(0.3, "inches")
      )
    ) +
    theme(
      legend.text = element_text(size = 18),
      legend.title = element_blank(),
      axis.text.y = element_text(size = 18),
      axis.text.x = element_text(size = 18, angle = 90, hjust = 1, vjust = 1),
      legend.key.size = unit(1.8, 'cm'), #change legend key size
      legend.key.height = unit(0.8, 'cm'), #change legend key height
      legend.key.width = unit(2.5, 'cm')
    )
  
  p
}

