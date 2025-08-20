#Random Forest Classifier

setwd("/Users/sianvienneau/Downloads/test2cho/test2cho")
library(dplyr)
library(readr)

# Read the data in 
df <- read_csv("echofeeding2.csv")

#Simplify data column names
colnames(df) <- c("Recording", "Timestamp", "Begin", "End", "Length", 
                  "StartFreq", "EndFreq", "PeakFreq", "Intensity", "Shape", "MaxFreq", "MinFreq", "Label")

#Ensure "Label" is a factor class
df$Label <- as.factor(df$Label)

#Subset the data that will be used to create the classifier
features <- df %>%
  select(Length, StartFreq, EndFreq,
         PeakFreq, MaxFreq, MinFreq, Label)

library(randomForest)

#Split into training and test sets
set.seed(42)
train_index <- sample(nrow(features), 0.7 * nrow(features))
train <- features[train_index, ]
test <- features[-train_index, ]

#Train model
model <- randomForest(Label ~ ., data = train, ntree = 100)

#Predict on test subset
predictions <- predict(model, test)

#Evaluate with predicted versus actual call types to find accuracy percentage
confusion <- table(Predicted = predictions, Actual = test$Label)
accuracy <- sum(diag(confusion)) / sum(confusion)
print(confusion)
cat("Accuracy:", round(accuracy * 100, 2), "%\n")

#Create plot to display confusion matrix
library(ggplot2)
confusion_df <- as.data.frame(confusion)

confusion_df$Actual <- factor(confusion_df$Actual, levels = rev(c("echolocation", "feeding buzz")))
confusion_df$Predicted <- factor(confusion_df$Predicted, levels = c("echolocation", "feeding buzz"))


ggplot(confusion_df, aes(x = Predicted, y = Actual, fill = Freq)) +
  geom_tile(color = "black") +
  geom_text(aes(label = Freq), size = 6, color = "white") +
  scale_fill_gradient(low = "skyblue", high = "navy") +
  labs(
    title = "Confusion Matrix",
    x = "Predicted Call Type",
    y = "Actual Call Type",
    fill = "Count"
  ) +
  theme_minimal(base_size = 14)

#Testing and training the model 
library(caret)

control <- trainControl(method = "cv", number = 5)  
rf_model <- train(Label ~ ., data = features, method = "rf", trControl = control)
print(rf_model)

#Retrieve confusion matrix and accuracy information
modelmatrix<- confusionMatrix(predictions, test$Label)
print(modelmatrix)

#Plot ROC curve for model

library(pROC)

#Generate probabilities
probs <- predict(model, test, type = "prob") 

#Create ROC object and plot to see how well the model classifies feeding buzzes (binary comparison)
roc_obj <- roc(test$Label, probs[, "feeding buzz"])
plot(roc_obj, main = "ROC Curve")

#Find AUC value for ROC curve
auc_value <- auc(roc_obj)
cat("AUC:", round(auc_value, 4), "\n")

#paste AUC in plot
text(0.0, 0.2, paste("AUC =", round(auc_value, 4)), col = "navy")

plot(roc_obj, 
     main = "ROC Curve", 
     col = "blue", 
     lwd = 2, 
     cex.lab = 1.2, 
     cex.axis = 1.1)

text(0.2, 0.2, 
     paste("AUC =", round(auc_value, 4)), 
     col = "navy", 
     cex = 1.2)

abline(a = 0, b = 1, 
       col = "gray", 
       lty = 2)





###Auto-detect calls###
library(bioacoustics)

library(tuneR)
wave45<- read_wav("/Users/sianvienneau/Downloads/test2cho/test2cho/02750045_20250128190416.wav")

#Detect calls in a single file
detections <- threshold_detection(
  "02750045_20250128190416.wav",
  threshold = 1,
  time_exp = 1,
  min_dur = 0.5,
  max_dur = 9,
  HPF = 30000,
  LPF = 50000,
  FFT_size = 512,
  FFT_overlap = 0.875
)

#View the spectrogram of the recording
library(seewave)

spectro(
  wave = readWave("02750045_20250128190416.wav"),
  flim = c(25,55),
  ovlp = 75,
  wl = 1024,
  collevels = seq(-40,0,by=2)
)

#Turn the detections into event variable data
events <- detections$data$event_data
events_echo <- data.frame(events)
write.csv(events, "allevents.csv")

#Detection extraction
library(tuneR)
library(seewave)
library(dplyr)

wave_path <- readWave("02750045_20250128190416.wav")

extract_features_from_events <- function(
    wave_path,
    events,
    output_csv = NULL,
    wl = 256,
    ovlp = 90,
    percentile_cutoff = 0.6
) {
  library(tuneR)
  library(seewave)
  library(dplyr)
  
  wave <- readWave(wave_path)
  
  # Convert timestamps to seconds
  start_sec <- as.numeric(as.difftime(events$starting_time, format = "%H:%M:%OS"))
  duration_sec <- events$duration / 1000
  end_sec <- start_sec + duration_sec
  
  feature_list <- lapply(seq_len(nrow(events)), function(i) {
    cat("Processing call", i, "\n")
    
    call <- tryCatch(
      cutw(wave, from = start_sec[i], to = end_sec[i], output = "Wave"),
      error = function(e) {
        cat("Could not extract call", i, ":", e$message, "\n")
        return(NULL)
      }
    )
    
    if (is.null(call) || length(call@left) < wl) {
      cat("Call", i, "is too short or invalid. Skipping.\n")
      return(NULL)
    }
    
    spec <- tryCatch(
      spectro(call, f = wave@samp.rate, wl = wl, ovlp = ovlp, plot = FALSE),
      error = function(e) {
        cat("Spectrogram failed on call", i, ":", e$message, "\n")
        return(NULL)
      }
    )
    
    amps <- spec$amp
    freqs <- spec$freq
    
    #Find the dominant frequency contour
    dom_freqs <- apply(amps, 2, function(col) {
      if (all(is.na(col))) return(NA)
      freqs[which.max(col)]
    })
    dom_freqs <- na.omit(dom_freqs)
    
    start_freq <- if (length(dom_freqs)) dom_freqs[1] else NA
    end_freq <- if (length(dom_freqs)) dom_freqs[length(dom_freqs)] else NA
    
    #Set frequency range above energy threshold
    row_avg <- rowMeans(amps, na.rm = TRUE)
    threshold <- quantile(row_avg, percentile_cutoff, na.rm = TRUE)
    sig_freqs <- freqs[row_avg > threshold]
    
    min_freq <- if (length(sig_freqs)) min(sig_freqs) else NA
    max_freq <- if (length(sig_freqs)) max(sig_freqs) else NA
    bandwidth <- if (length(sig_freqs)) max_freq - min_freq else NA
    
    data.frame(
      File = events$filename[i],
      StartTime_sec = start_sec[i],
      EndTime_sec = end_sec[i],
      Duration_ms = events$duration[i],
      PeakFreq_Hz = events$freq_max_amp[i],
      MinFreq_Hz = min_freq,
      MaxFreq_Hz = max_freq,
      StartFreq_Hz = start_freq,
      EndFreq_Hz = end_freq,
      Bandwidth_Hz = bandwidth,
      SNR = events$snr[i]
    )
  })
  
  features_df <- bind_rows(feature_list)
  
  if (!is.null(output_csv)) {
    write.csv(features_df, output_csv, row.names = FALSE)
    cat("Features saved to", output_csv, "\n")
  }
  
  return(features_df)
}


##Test bioacoustics detections in random forest##


#Export detection data to csv (for one recording)

features_df <- extract_features_from_events(
  wave_path = "02750045_20250128190416.wav",
  events = detections$data$event_data,
  output_csv = "classified_features2.csv"
)

read.csv("classified_features2.csv")

#Make sure names match the Random Forest classifier dataset names
colnames(features_df) <- c("Recording", "Begin", "End", "Length", 
                           "PeakFreq", "MinFreq", "MaxFreq", "StartFreq", "EndFreq", "Bandwidth", "SNR")


#Match model test column names with training set
library(dplyr)
featuresdf_trimmed <- features_df %>% select(-Begin, -End, -Recording)


##Run predictions through random forest##

#Predict class labels 
featuresdf_trimmed$Prediction <- predict(rf_model, newdata = featuresdf_trimmed)

#Predict class probabilities
probs <- predict(rf_model, newdata = featuresdf_trimmed, type = "prob")

# Add max probability as confidence ####cannot get this to work
featuresdf_trimmed$Confidence <- apply(probs, 1, max)

write.csv(featuresdf_trimmed, "autodetecttest2.csv", row.names = FALSE)
read.csv("autodetecttest2.csv")



##Using annotated data in Random Forest model##

#Read in annotated data
label542<- read.csv("542label.csv")

#Rename columns to match Random Forest
colnames(label542) <- c("Recording", "Timestamp", "Begin", "End", "Length", 
                        "StartFreq", "EndFreq", "PeakFreq", "Shape", "MaxFreq", "MinFreq", "Label")

# Keep only relevant feature columns (no filename, timestamp, etc.)
label542 <- label542[, c("Length", "PeakFreq", "MinFreq", "MaxFreq", "StartFreq", "EndFreq", "Shape", "Label")]

#Test predictions
label542$Prediction <- predict(rf_model, newdata = label542)

preds1 <- predict(rf_model, newdata = label542)
probs1 <- predict(rf_model, newdata = label542, type = "prob")
label542$Prediction <- preds1
label542$Confidence <- apply(probs1, 1, max)

table(Predicted = label542$Prediction, Actual = label542$Label)


write.csv(label542, "542pred.csv", row.names = FALSE)
 
label542
