# Theme for plotting
myTheme <-   theme(legend.key = element_rect(fill = "white"),
                   legend.title = element_blank(),
                   panel.background = element_rect(fill = NA),
                   panel.grid.major = element_line(colour = "lightgray", 
                                                   size = 0.25),
                   panel.grid.minor = element_line(colour = "lightgray", 
                                                   size = 0.1),
                   axis.line = element_line(size = 0.75, 
                                            colour = "black"),
                   legend.text = element_text(size = 8),
                   axis.text = element_text(size = 8, color = "black"),
                   axis.title = element_text(size = 8, color = "black"))
