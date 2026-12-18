# Use the reach layer already loaded in this RStudio session.
fields <- sf::st_drop_geometry(reaches)
names(fields) <- tolower(names(fields))
stopifnot(
  !anyDuplicated(fields$reach_id),
  all(is.finite(fields$length_m) & fields$length_m > 0)
)

# Convert node IDs to integer indices for fast network traversal.
nodes <- unique(c(fields$from_node, fields$to_node))
from <- match(fields$from_node, nodes)
to <- match(fields$to_node, nodes)
incoming <- split(seq_along(to), factor(to, levels = seq_along(nodes)))

# Trace upstream from the terminal node of the gage reach.
gage_node <- match(91849, nodes)
stopifnot(!is.na(gage_node), !(gage_node %in% from))

queue <- integer(nrow(fields) + 1L)
queue[1] <- gage_node
last <- 1L
current <- 1L
downstream_first <- integer(nrow(fields))

while (current <= last) {
  upstream <- incoming[[queue[current]]]
  if (length(upstream) > 0L) {
    slots <- last + seq_along(upstream)
    queue[slots] <- from[upstream]
    downstream_first[slots - 1L] <- upstream
    last <- last + length(upstream)
  }
  current <- current + 1L
}

# Route headwaters first. At junctions, use the longest upstream arrival.
route_order <- rev(downstream_first[seq_len(last - 1L)])
alpha <- 0.00025  # hours per meter, chosen for visualization
travel_hr <- alpha * fields$length_m
arrival_at_node <- numeric(length(nodes))
cumulative_hr <- rep(NA_real_, nrow(fields))

for (i in route_order) {
  cumulative_hr[i] <- arrival_at_node[from[i]] + travel_hr[i]
  arrival_at_node[to[i]] <- max(arrival_at_node[to[i]], cumulative_hr[i])
}

routed_reaches <- reaches[route_order, ]
routed_reaches$travel_time_hr <- travel_hr[route_order]
routed_reaches$cumulative_time_hr <- cumulative_hr[route_order]
routed_reaches$lag_hr <- round(cumulative_hr[route_order])

cat("Reaches routed:", nrow(routed_reaches), "\n")
cat("Reaches outside the gage network:", nrow(reaches) - nrow(routed_reaches), "\n")
cat("Longest modeled travel time:", round(max(cumulative_hr, na.rm = TRUE), 2), "hours\n")