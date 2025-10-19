# -PCA-K-means-algorithm-and-ANOVA
library(readxl) 
library(tidyverse)
getwd()


setwd("C:/Users/meghas/Downloads")


######

library(readxl)

# Load the data

data1 <- read_excel("Biochar.Chemical.Analysis.SH.Unit.Change.xlsx", 
                    sheet = "Data")  

# Convert specified columns to numeric

cols_to_convert <- c("W","P(%)" ,"P(DO)","Al(%)", "Al(DO)",
                     "Cd") 

#data1[data1 <= 0.01] <- NA


data1 <- data1 %>%
  mutate_at(vars(all_of(cols_to_convert)), ~as.numeric(.)) 

variable_names <- colnames(data1)[5:ncol(data1)]

data_subset <- data1[, 5:ncol(data1)]



# Setting up plot layout (e.g., 2 rows, 3 columns) before plotting

par(mfrow = c(2, 3))  

# Looping through each variable and create Q-Q plots

for (i in 1:ncol(data_subset)) {
  qqnorm(data_subset[[i]], main = paste("Q-Q Plot of", variable_names[i]))
  qqline(data_subset[[i]])
} 


for (i in 1:ncol(data_subset)) {
  hist(data_subset[[i]], 
       main = paste("Histogram of", colnames(data_subset)[i]),
       xlab = colnames(data_subset)[i])
}



##################################################################3
###################################################################

library(MVA) 

par(mfrow=c(2,2)) 

bv2<-function(x,nx=0,maxy=0,jit=F){
  if (jit==T){x<-apply(x,2,jitter)}
  x<-as.data.frame(x)
  nvars<-ncol(x)
  ngraphs<-choose(nvars,2)
  if (nx==0){
    nx<-ceiling(sqrt(ngraphs))}
  ny<-ceiling(ngraphs/nx)
  if (maxy>0){
    if (ny>maxy){par(ask=TRUE)}
    ny<-maxy}
  par(mfrow=c(ny,nx))
  for (i in 1:(nvars-1)){
    for (j in (i+1):nvars){
      bvbox(cbind(x[,i],x[,j]),xlab=colnames(x)[i],ylab=colnames(x)[j])}}
  par(mfrow=c(1,1))
  par(ask=FALSE)
} 
 
bv2(data_subset, maxy=1)  

#principle component Analysis

pca<-prcomp(data_subset,scale=TRUE)
pca
print(pca$rotation, cutoff = 0)
fviz_eig(pca)
fviz_pca_ind(pca)
plot(pca$x[,1:2])
biplot(pca,scale=1)
pc_scores <- as.data.frame(pca$x)  # contains PC1, PC2, ...
pc_scores
pc_data <- pca$x[, 1:2]  # use only PC1 and PC2

#kmeans Clustering

kmeans_groups <- kmeans(pc_data, centers = 4)$cluster
kmeans_groups 
pc_scores$group <- factor(kmeans_groups)
pc_scores$group

library(ggplot2)
pc_scores$Sample <- rownames(pc_scores)

ggplot(pc_scores, aes(x = PC1, y = PC2, color = group, label = Sample)) +
  geom_point(size = 3) +
  geom_text(vjust = -1.2, size = 3) +
  theme_minimal() +
  labs(title = "K-means Clustering of Biochar Samples on PCA Axes",
       color = "Cluster Group")






