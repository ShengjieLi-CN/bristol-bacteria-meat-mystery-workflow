library(ape)
library(cluster)

dir.create("result_new", showWarnings = FALSE)
alignment <- read.dna("all_sequences_aligned.fasta", format = "fasta")
raw_dist <- dist.dna(alignment, model = "raw", pairwise.deletion = TRUE)
jc_dist <- dist.dna(alignment, model = "JC69", pairwise.deletion = TRUE)
raw_matrix <- as.matrix(raw_dist)
jc_matrix <- as.matrix(jc_dist)
write.csv(data.frame(seq_header = rownames(raw_matrix), round(raw_matrix, 6), check.names = FALSE), file.path("result_new", "pairwise_distances_raw.csv"), row.names = FALSE)
write.csv(data.frame(seq_header = rownames(jc_matrix), round(jc_matrix, 6), check.names = FALSE), file.path("result_new", "pairwise_distances_jc69.csv"), row.names = FALSE)
pcoa <- cmdscale(jc_dist, k = 10, eig = TRUE)
pcoa_df <- as.data.frame(pcoa$points)
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))
coords <- pcoa_df[, paste0("PCoA", 1:10)]
pcoa_dist <- dist(coords)
k_values <- 2:10
mean_silhouette <- numeric(length(k_values))
set.seed(123)
for (i in seq_along(k_values)) {
  km <- kmeans(coords, centers = k_values[i], nstart = 25)
  sil <- silhouette(km$cluster, pcoa_dist)
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}
optimal_k <- k_values[which.max(mean_silhouette)]
set.seed(123)
km_optimal <- kmeans(coords, centers = optimal_k, nstart = 25)
pcoa_df$cluster_id <- km_optimal$cluster
pcoa_df$new_header <- rownames(pcoa_df)
write.csv(pcoa_df, file.path("result_new", "pcoa_coordinates_and_clusters.csv"), row.names = FALSE)
print(data.frame(k = k_values, mean_silhouette = mean_silhouette))
print(table(pcoa_df$cluster_id))
