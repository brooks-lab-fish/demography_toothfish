# =====================================================================
# 00_map_ross_sea_mpa.R
# Map of the Ross Sea region MPA (CCAMLR CM 91-05) with bathymetry.
#
# Layout copied from the reference figure: polar view with 180 degrees up,
# black frame with lon/lat labels on the frame, scale bar top-left,
# Antarctica inset top-right, title and legend bottom-left, star marker.
# Added: GEBCO bathymetry (blue classes) and isobaths; one colour per zone
# type (General Protection, Special Research, Krill Research).
# Isobaths (500, 1500, 2500 m) are drawn without labels; the depths are given
# in the figure caption.
#
# Data, all from the CCAMLR GIS through the CCAMLRGIS package:
#   * MPA boundaries   load_MPAs()
#   * coastline        load_Coastline()  (land and ice shelves)
#   * bathymetry       load_Bathy()      (GEBCO 2024, reprojected by CCAMLR)
# Layers are downloaded once and cached in DATA_DIR. Later runs are offline.
#
# Packages: CCAMLRGIS, sf, terra, dplyr, ggplot2, cowplot (all on CRAN).
# Author: Etienne Rouby
# =====================================================================

library(CCAMLRGIS)
library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(cowplot)

# ---------------------- SETTINGS -------------------------------------
DATA_DIR <- file.path("data", "gis")          # cache for the CCAMLR layers
OUT_DIR  <- file.path("outputs", "maps")
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)

BATHY_RES <- 2500        # GEBCO resolution in m: 500, 1000, 2500 or 5000
# (2500 is ~300 MB once; 5000 is quick for a first try)
PLOT_RES  <- 5000        # resolution used for drawing (aggregated), in m

# Polar projection with 180 degrees pointing up
CRS_MAP <- "+proj=laea +lat_0=-90 +lon_0=180 +datum=WGS84 +units=m +no_defs"

# Map window, in degrees (lon from west to east across the dateline)
LON_MIN <- 150;  LON_MAX <- -150     # 150E -> 150W
LAT_MIN <- -86;  LAT_MAX <- -56

# Depth classes (m) and their colours, shallow (light) to deep (dark)
DEPTH_BREAKS <- c(0, 500, 1000, 1500, 2000, 2500, 3000, 4000, 5000, Inf)
DEPTH_COLS   <- c("#EAF3FA", "#D3E6F3", "#B8D6EC", "#9AC4E2", "#7CB0D7",
                  "#5E9BCB", "#4482BA", "#2E68A3", "#1E4F86")
ISOBATHS     <- c(500, 1500, 2500)      # contour lines drawn and labelled

# One colour per zone type (fill is drawn semi-transparent over the bathymetry)
ZONE_COLS <- c("General Protection Zone" = "#C2187A",
               "Special Research Zone"   = "#F2B705",
               "Krill Research Zone"     = "#2E9E5B")
ZONE_ALPHA <- 0.35

LAND_COL <- "grey80"
ICE_COL  <- "white"
INK      <- "black"

# Marker (as the red star of the reference map). Set to NULL to remove.
STAR <- NULL                            # was McMurdo Sound: c(lon = 166.7, lat = -77.8)

# Text placed on the map: label, lon, lat, size, angle, fontface
MAP_TEXT <- tribble(
  ~label,                      ~lon,   ~lat,  ~size, ~angle, ~face,
  "Southern Ocean",             168,   -57.5,   5.5,    0,   "plain",
  "Ross Sea",                  -165,   -66.5,   5.5,    0,   "plain",
  "Pacific-Antarctic Ridge",   -178,   -61.3,   3.6,  -12,   "italic",
  "Ross Ice\nShelf",            178,   -81.5,   4.2,    0,   "plain"
)

# ---------------------- 1. LOAD (AND CACHE) THE LAYERS ---------------
layers_file <- file.path(DATA_DIR, "ccamlr_layers.RData")
if(!file.exists(layers_file)){
  MPAs      <- load_MPAs()
  Coastline <- load_Coastline()
  save(MPAs, Coastline, file = layers_file, compress = "xz")
}
load(layers_file)

bathy_file <- file.path(DATA_DIR, paste0("GEBCO2024_", BATHY_RES, ".tif"))
if(!file.exists(bathy_file)){
  old_wd <- setwd(DATA_DIR)                     # load_Bathy() saves in getwd()
  invisible(load_Bathy(LocalFile = FALSE, Res = BATHY_RES))
  setwd(old_wd)
}
bathy <- rast(bathy_file)

# Check the zone names once: the classification below relies on them
cat("MPA labels in the CCAMLR layer:\n")
print(sort(unique(MPAs$GAR_Short_Label)))

# ---------------------- 2. MAP WINDOW --------------------------------
# A lon/lat box, densified so its edges follow parallels and meridians,
# projected; its bounding box is the frame of the map.
lon_seq <- c(seq(LON_MIN, 180, by = 1), seq(-180, LON_MAX, by = 1))
window_ll <- rbind(cbind(lon_seq, LAT_MAX),
                   cbind(rev(lon_seq), LAT_MIN),
                   c(lon_seq[1], LAT_MAX))
window_ll[, 1] <- ifelse(window_ll[, 1] < 0, window_ll[, 1] + 360, window_ll[, 1])
window <- st_sfc(st_polygon(list(window_ll)), crs = 4326) %>%
  st_wrap_dateline() %>%
  st_transform(CRS_MAP)
bb <- st_bbox(window)
frame <- st_as_sfc(bb)

# ---------------------- 3. PREPARE THE LAYERS ------------------------
# MPA zones, grouped by type
zones <- MPAs %>%
  st_transform(CRS_MAP) %>%
  mutate(label = paste(GAR_Short_Label, GAR_Name),
         zone  = case_when(grepl("GPZ", label) ~ "General Protection Zone",
                           grepl("SRZ", label) ~ "Special Research Zone",
                           grepl("KRZ", label) ~ "Krill Research Zone",
                           TRUE                ~ NA_character_)) %>%
  filter(!is.na(zone)) %>%
  st_make_valid() %>%
  group_by(zone) %>%
  summarise(.groups = "drop") %>%
  mutate(zone = factor(zone, levels = names(ZONE_COLS)))
if(nrow(zones) == 0) stop("No RSRMPA zone found: check the labels printed above.")

# Coastline: land and ice shelves (the CCAMLR layer has a 'surface' column)
coast <- Coastline %>% st_transform(CRS_MAP) %>% st_make_valid()
if(!"surface" %in% names(coast)) coast$surface <- "Land"
coast_map <- suppressWarnings(st_intersection(coast, frame))

# Bathymetry: crop in the native projection, reproject, aggregate, classify
window_native <- st_transform(st_buffer(frame, 100000), crs(bathy))
bathy_map <- bathy %>%
  crop(vect(window_native)) %>%
  project(CRS_MAP, res = PLOT_RES, method = "bilinear") %>%
  crop(ext(bb$xmin, bb$xmax, bb$ymin, bb$ymax))
bathy_map[bathy_map >= 0] <- NA                    # land and ice: not drawn

depth_labels <- paste0(head(DEPTH_BREAKS, -1), "-", DEPTH_BREAKS[-1])
depth_labels[length(depth_labels)] <- paste0("> ", DEPTH_BREAKS[length(DEPTH_BREAKS) - 1])

bathy_df <- as.data.frame(bathy_map, xy = TRUE, na.rm = TRUE) %>%
  rename(elev = 3) %>%
  mutate(depth_class = cut(-elev, breaks = DEPTH_BREAKS, labels = depth_labels,
                           right = FALSE))

# Isobaths (contour lines), drawn one depth at a time so that each line
# keeps its depth (the 'level' attribute of as.contour() can come back NA)
isobaths <- lapply(ISOBATHS, function(z){
  as.contour(bathy_map, levels = -z) %>%
    st_as_sf() %>%
    mutate(depth = z) %>%
    select(depth)
})
isobaths <- do.call(rbind, isobaths)

# Text, star and scale bar positions in map coordinates
to_map <- function(lon, lat){
  st_coordinates(st_transform(st_sfc(st_multipoint(cbind(lon, lat)), crs = 4326), CRS_MAP))
}
txt_xy <- to_map(MAP_TEXT$lon, MAP_TEXT$lat)
MAP_TEXT <- MAP_TEXT %>% mutate(x = txt_xy[, 1], y = txt_xy[, 2])

# Scale bar, top-left
SCALE_KM <- 500
sb_x0 <- bb$xmin + 0.05 * (bb$xmax - bb$xmin)
sb_y  <- bb$ymax - 0.06 * (bb$ymax - bb$ymin)
scale_bar <- tibble(x = sb_x0, xend = sb_x0 + SCALE_KM * 1000, y = sb_y)

# ---------------------- 4. MAIN MAP ----------------------------------
theme_map <- theme_void(base_size = 11) +
  theme(panel.border    = element_rect(colour = INK, fill = NA, linewidth = 1),
        axis.text       = element_text(size = 10, colour = INK),
        axis.ticks      = element_line(colour = INK, linewidth = 0.5),
        axis.ticks.length = unit(-0.15, "cm"),          # ticks inside the frame
        plot.margin     = margin(8, 8, 8, 8),
        legend.position = c(0.015, 0.015),
        legend.justification = c(0, 0),
        legend.box      = "vertical",
        legend.box.just = "left",
        legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
        legend.margin   = margin(4, 6, 4, 6),
        legend.title    = element_text(size = 9, face = "bold"),
        legend.text     = element_text(size = 8.5),
        legend.key.size = unit(0.42, "cm"))

p_main <- ggplot() +
  # bathymetry
  geom_raster(data = bathy_df, aes(x, y, fill = depth_class)) +
  scale_fill_manual(values = setNames(DEPTH_COLS, depth_labels),
                    name = "Depth (m)", drop = FALSE,
                    guide = guide_legend(order = 2, ncol = 2)) +
  geom_sf(data = isobaths, colour = "grey15", linewidth = 0.25) +
  # MPA zones: transparent fill per type, then solid outlines
  geom_sf(data = zones, aes(colour = zone), fill = NA, linewidth = 0) +
  lapply(names(ZONE_COLS), function(z)
    geom_sf(data = filter(zones, zone == z), fill = ZONE_COLS[[z]],
            alpha = ZONE_ALPHA, colour = NA)) +
  geom_sf(data = zones, aes(colour = zone), fill = NA, linewidth = 0.7) +
  scale_colour_manual(values = ZONE_COLS, name = "Ross Sea region MPA", drop = FALSE,
                      guide = guide_legend(order = 1, override.aes = list(
                        fill = alpha(ZONE_COLS, ZONE_ALPHA), linewidth = 0.7))) +
  # coastline: ice shelves then land
  geom_sf(data = filter(coast_map, surface != "Land"), fill = ICE_COL,
          colour = "grey40", linewidth = 0.2) +
  geom_sf(data = filter(coast_map, surface == "Land"), fill = LAND_COL,
          colour = "grey30", linewidth = 0.2) +
  # place names
  geom_text(data = MAP_TEXT, aes(x, y, label = label, size = size, angle = angle,
                                 fontface = face),
            colour = INK, lineheight = 0.9) +
  scale_size_identity() +
  # scale bar
  geom_segment(data = scale_bar, aes(x = x, xend = xend, y = y, yend = y),
               linewidth = 1.2, colour = INK) +
  annotate("text", x = mean(c(scale_bar$x, scale_bar$xend)), y = sb_y,
           label = paste(SCALE_KM, "km"), vjust = -0.7, size = 3.6) +
  # lon/lat on the frame, no graticule lines
  coord_sf(crs = CRS_MAP, datum = 4326, expand = FALSE,
           xlim = c(bb$xmin, bb$xmax), ylim = c(bb$ymin, bb$ymax),
           label_axes = list(top = "E", left = "N", right = "N")) +
  scale_x_continuous(breaks = c(160, 170, 180, -170, -160)) +
  scale_y_continuous(breaks = c(-60, -70, -80)) +
  theme_map +
  theme(panel.grid = element_blank())

if(!is.null(STAR)){
  star_xy <- to_map(STAR["lon"], STAR["lat"])
  p_main <- p_main +
    annotate("point", x = star_xy[1], y = star_xy[2], shape = 23, size = 3.4,
             fill = "red", colour = INK, stroke = 0.6)
}

# ---------------------- 5. INSET: ANTARCTICA -------------------------
# Antarctica on a semi-transparent disc centred on the South Pole, instead of
# a white square. INSET_ALPHA sets the opacity of the disc (1 = opaque).
INSET_FILL  <- "white"
INSET_ALPHA <- 0.6

coast_all <- coast
pole <- st_sfc(st_point(c(0, 0)), crs = CRS_MAP)       # South Pole in this projection

# Radius: far enough to hold the continent and all MPA zones, plus 5%.
# Layers built with summarise() or st_make_valid() can mix POLYGON and
# MULTIPOLYGON (type GEOMETRY), which st_coordinates() refuses: cast to
# simple polygons first.
polygon_xy <- function(x){
  suppressWarnings(
    x %>%
      st_geometry() %>%
      st_collection_extract("POLYGON") %>%
      st_cast("POLYGON") %>%
      st_coordinates()
  )[, c("X", "Y")]
}
zone_xy  <- polygon_xy(zones)
land_xy  <- polygon_xy(filter(coast_all, surface == "Land"))
R_INSET  <- 1.05 * max(sqrt(rowSums(zone_xy^2)),
                       quantile(sqrt(rowSums(land_xy^2)), 0.995))
disc     <- st_buffer(pole, R_INSET, nQuadSegs = 90)
frame_in <- st_intersection(st_cast(frame, "LINESTRING"), disc)   # map window, clipped to the disc
inset_bb <- st_bbox(disc)

p_inset <- ggplot() +
  geom_sf(data = disc, fill = alpha(INSET_FILL, INSET_ALPHA),
          colour = "grey30", linewidth = 0.3) +
  geom_sf(data = filter(coast_all, surface != "Land"), fill = "#D6EAF5",
          colour = NA) +
  geom_sf(data = filter(coast_all, surface == "Land"), fill = "white",
          colour = "grey20", linewidth = 0.2) +
  geom_sf(data = zones, aes(fill = zone), colour = NA, alpha = 0.9) +
  scale_fill_manual(values = ZONE_COLS, guide = "none") +
  geom_sf(data = frame_in, colour = INK, linewidth = 0.4) +
  annotate("text", x = 0, y = -4e5, label = "Antarctica", size = 3.4) +
  coord_sf(crs = CRS_MAP, datum = NA, expand = FALSE,
           xlim = c(inset_bb$xmin, inset_bb$xmax),
           ylim = c(inset_bb$ymin, inset_bb$ymax)) +
  theme_void()                                   # no background: only the disc shows

# ---------------------- 6. ASSEMBLE AND SAVE -------------------------
# Width/height follow the map window so the frame is not distorted
asp <- as.numeric((bb$ymax - bb$ymin) / (bb$xmax - bb$xmin))
W   <- 8
H   <- W * asp

# Area of the MPA, ice shelves included: 2.09 million km2 (Brooks et al. 2021,
# Marine Policy 134:104795). Without the ice shelves: 1.55 million km2
# (Ainley et al. 2024). The text of the paper uses "more than 2 million km2".
AREA_LABEL <- expression("2.09 million km"^2)

# Title and area sit lower and smaller than before, in the grey land area
# between the coastline and the legend, so they do not cross the map lines.
fig <- ggdraw(p_main) +
  draw_plot(p_inset, x = 0.725, y = 0.715, width = 0.21, height = 0.21) +
  draw_label("Ross Sea Region\nMarine Protected Area", x = 0.07, y = 0.42,
             hjust = 0, size = 14, lineheight = 0.95) +
  draw_label(AREA_LABEL, x = 0.07, y = 0.37,
             hjust = 0, size = 11)

ggsave(file.path(OUT_DIR, "ross_sea_mpa_bathymetry.pdf"), fig, width = W, height = H)
ggsave(file.path(OUT_DIR, "ross_sea_mpa_bathymetry.png"), fig, width = W, height = H,
       dpi = 400, bg = "white")
cat("Saved in", OUT_DIR, "\n")
