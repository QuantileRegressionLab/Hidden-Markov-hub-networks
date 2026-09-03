# t_aggr_stations <- merge(
#   t_aggr,
#   filter_stations,
#   by = "AirQualityStationEoICode"
# )





map_stations <- function(data, NUTS_extborder = "NUTS2", NUTS_intborder = "NUTS3",
                         color = TRUE, dynamic = FALSE) {
  
  stations <- EEAaq_get_dataframe(dataframe = "stations")
  filter_stations <- stations %>% dplyr::filter(.data$AirQualityStationEoICode %in% 
                                                  unique(data$AirQualityStationEoICode))
  AOI <- unique(filter_stations[[paste0("NUTS", EEAaq:::code_extr(NUTS_extborder), 
                                        "_ID")]])
  pollutants <- EEAaq_get_dataframe(dataframe = "pollutant")
  LAU <- EEAaq_get_dataframe(dataframe = "LAU")
  LAU <- dplyr::rename(LAU, geometry = Lau_geometry)
  sf::st_geometry(LAU) <- "geometry"
  LAU <- LAU[LAU$ISO %in% unique(filter_stations$ISO) & grepl(pattern = paste(AOI, 
                                                                              sep = "", collapse = "|"), x = LAU$NUTS3_ID), ]
  NUTS <- EEAaq_get_dataframe(dataframe = "NUTS") %>% dplyr::filter(.data$LEVL_CODE %in% 
                                                                      c(EEAaq:::code_extr(NUTS_extborder), EEAaq:::code_extr(NUTS_intborder)), 
                                                                    grepl(pattern = paste(AOI, sep = "", collapse = "|"), 
                                                                          x = .data$NUTS_ID), .data$CNTR_CODE %in% unique(filter_stations$ISO))
  
  mappa <- NUTS %>% dplyr::filter(.data$LEVL_CODE == 2, 
                                  .data$NUTS_ID %in% unique(filter_stations$NUTS2_ID)) %>% 
    sf::st_as_sf()
  zone_name <- mappa %>% sf::st_drop_geometry() %>% dplyr::pull(.data$NUTS_ID)
  
  mappa_internal <- dplyr::filter(sf::st_as_sf(NUTS), 
                                  .data$LEVL_CODE == 3)
  
  ############################
  data_mean <- data.frame(NUTS_NAME = names(Y), value = colMeans(Y))
  merged_mappa_internal <- mappa_internal %>%
    full_join(data_mean, by = "NUTS_NAME")
  # merged_data <- st_as_sf(merged_data, crs = st_crs(provinces))
  # centroids <- st_centroid(merged_data)
  
  # build_map <- 
  
  ggplot2::ggplot() + ggplot2::geom_sf(data = mappa, 
                                       fill = NA, lwd = 0.4, col = "black") + 
    ggplot2::geom_sf(data = mappa_internal, fill = NA, lwd = 0.7) + geom_sf(data = merged_mappa_internal, aes(fill = value)) + scale_fill_viridis_c(option = "viridis", name = "PM10", na.value = "lightgray") +
    ggplot2::geom_point(data = filter_stations, aes(Longitude, Latitude), col = "red") +
    labs(
      # title = paste0("Italian Provinces (", year, ")", sep = ""),
      # subtitle = "Red dots are province centroids",
      x = "Longitude", y = "Latitude") +
    theme_minimal() +
    theme(legend.title = element_blank(), text = element_text(size = 20))
  ############################
}
  
###############################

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

