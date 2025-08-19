##Statistical Analysis##

setwd("/Users/sianvienneau/Downloads/test2cho/test2cho")

#Comparing Buzz types#

#Read in data
buzz <- read.csv("feedingchirpbuzz.csv")
buzz$Label <- as.factor(buzz$Label)


#Simplify column names
colnames(buzz) <- c("Recording", "Timestamp", "Begin", "End", "Length", 
                    "StartFreq", "EndFreq", "PeakFreq", "MinFreq","MaxFreq", "Shape", "Label")

###Peak frequency comparison between buzz type##

#Check normality of data
shapiro.test(buzz$PeakFreq)

#Test normality for transformed data
buzz$log_peak <- log(buzz$PeakFreq)
shapiro.test(buzz$log_peak)
buzz$sqrt_peak <- sqrt(buzz$PeakFreq)
shapiro.test(buzz$sqrt_peak) 
buzz$invpeak <- 1/(buzz$PeakFreq)
shapiro.test(buzz$invpeak)
buzz$cubepeak <- sign(buzz$PeakFreq) * abs(buzz$PeakFreq)^(1/3)
shapiro.test(buzz$cubepeak)

#Mann Whitney U test for peak frequency by buzz type
wilcox.test(PeakFreq ~ Label, data = buzz)

###Buzz length comparison between buzz types##

#Check normality of data
shapiro.test(buzz$Length)

#Test normality for transformed data
buzz$log_length <- log(buzz$Length)
shapiro.test(buzz$log_length)
buzz$sqrt_length <- sqrt(buzz$Length)
shapiro.test(buzz$sqrt_length)
buzz$cubelength <- sign(buzz$Length) * abs(buzz$Length)^(1/3)
shapiro.test(buzz$cubelength)
sqrt_transformed <- sqrt(max(buzz$Length) + 1 - buzz$Length)
shapiro.test(sqrt_transformed)
cube_transformed <- (max(buzz$Length) + 1 - buzz$Length)^(1/3)
shapiro.test(cube_transformed)
log_transformed <- log(max(buzz$Length) + 1 - buzz$Length)
shapiro.test(log_transformed)
buzz$reverselength <- max(buzz$Length + 1) - buzz$Length
shapiro.test(buzz$reverselength)

#Mann Whitney U test for call length by buzz types
wilcox.test(Length ~ Label, data = buzz)


###Buzz Sequence Analysis###
#t-SNE comparing buzz sequence#

#read in data
buzzsequence <- read.csv("buzzsequence(ms).csv")
buzzsequence$Call.type <- as.factor(buzzsequence$Call.type)

#Keep only numeric columns
numeric_data <- buzzsequence[, c("seq.fun", "dis.fun", "Repetition.number")]

#Scale numeric data
scaled_numeric <- scale(numeric_data)

#PCA
pca_result <- prcomp(scaled_numeric)
tsne_input <- pca_result$x[, 1:3]  # You can keep all PCs here since it's low-dim


#Perform t-SNE using PCA results
library(Rtsne)

set.seed(42)  

tsne_result <- Rtsne(tsne_input, dims = 2, perplexity = 5, verbose = TRUE)

#Plot t-SNE dimensions (2D)
library(ggplot2)

tsne_df <- data.frame(tsne_result$Y)
tsne_df$Call.type <- buzzsequence$Call.type

ggplot(tsne_df, aes(x = X1, y = X2, color = Call.type, shape = Call.type)) +
  geom_point(size = 4) +
  labs(
    title = "t-SNE of Buzz Types",
    x = "t-SNE Dimension 1",
    y = "t-SNE Dimension 2",
    color = "Buzz Call Type",
    shape = "Buzz Call Type"
  ) +
  scale_color_manual(values = c("chirp buzz" = "#FF69B4", "feeding buzz" = "forestgreen")) +
  theme_bw() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )


###Interspecies Call Comparisons###

species <- read.csv("species2.csv")
species.trim <- species[c("species", "measurement", "mean", "sd")]

species$sd <- as.numeric(species$sd)

#Plot interspecies echolocation measurements

library(ggplot2)
library(RColorBrewer)
library(ggtext)

ggplot(species, aes(x = measurement, y = mean, fill = species)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.6), width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                position = position_dodge(width = 0.6),
                width = 0.2,
                color = "black") +
  scale_x_discrete(labels = c(
    "peak_freq" = "Peak Frequency (kHz)",
    "length" = "Call Length (ms)",
    "max_freq" = "Maximum Frequency (kHz)",
    "min_freq" = "Minimum Frequency (kHz)"
  )) +
  labs(
    title = "<b><i>Emballonuridae</i> Echolocation Pulse Comparisons</b>", 
    x = "Measurement Type (kHz)",
    y = "Mean Call Characteristics ± SD",
    fill = "Species"
  ) +
  theme(
    plot.title = element_markdown(hjust = 0.5)
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(hjust = 0.5),
    legend.position = "bottom",
    text = element_text(size = 12),
    plot.title = ggtext::element_markdown(hjust = 0.5)
  ) +
  scale_fill_manual(
    values = RColorBrewer::brewer.pal(4, "Set2"),
    labels = c(
      "c.afra" = expression(italic("C. afra")),
      "c.seychellensis" = expression(italic("C. seychellensis")),
      "s.flaviventris" = expression(italic("S. flaviventris")),
      "t.mauritianus" = expression(italic("T. mauritianus"))
    )
  )


