```{r echo=FALSE, warning=FALSE, message=FALSE}

setwd(WD)

library(DESeq2)
library(mixOmics)
library(viridis) 
library(pheatmap)

```

  
# II. Import data
   
## Import metadata   
   
```{r, echo=FALSE, message=FALSE, warning=FALSE}

############
# METADATA #
############

## load metadata object 

load(file= paste(WD,"metadata.RData",sep=""))

metadata


## Subset metadata for M vs C

metadata <- metadata[c(1:10,21:30),]

```


   
### seqCluster from both rounds (merged)
   
Counts matrix for meged rounds, as raw data.   
   
```{r echo=FALSE, results='hide'}

#################
# MERGED ROUNDS #
#################


seqcl <- read.table(file = '/dades/home/aredondo/Projects/HD/seqfiles/processed/collapse/res/cluster/counts.tsv', sep = '\t', header = TRUE)

dim(seqcl)

##  save annotation column 

keep.ann <- seqcl[,3]

## keep only counts data columns

counts.cl <-seqcl[,4:ncol(seqcl)]


dim(seqcl)



# find how many miRNA

dim(seqcl[grep("miRNA",seqcl$ann),]) # 52

```   

    
#### Apply filtering criteria to raw data. NLT 10 counts (rowSums) in NLT 2 samples

```{r}

# Remove low counts, 10 counts cutoff in NLT 2 samples 

keep.cl_10.2 <- rowSums(counts.cl>10)>=2

filtering_10.2 <- rbind(table(keep.cl_10.2),round(prop.table(table(keep.cl_10.2)/length(keep.cl_10.2)),2))

colnames(filtering_10.2) <- c("remove","keep")
rownames(filtering_10.2) <- c("total","relative")

filtering_10.2

```

 
```{r}

## Subset smalls with filtering criteria: keep for each round not less than the sum of 5 counts in not less than 2 samples ----------------------------------------------------

counts.cl.10.2 <- counts.cl[keep.cl_10.2,]


##  save annotation column 

keep.ann.10.2 <- seqcl[keep.cl_10.2,1:3]

```




### subset for different small RNAs

```{r}


### create subsets

# create counts matrix with annotation
counts.cl.10.2.ann <- seqcl[keep.cl_10.2,]

### miRNAs-----------------------------------------

# grep for miRNAs in the filtered counts matrix still keeping annotation
mirnas.mat <- counts.cl.10.2.ann[grep("miRNA",counts.cl.10.2.ann$ann),]

# keep the idx of mirnas for later identification
mirnas.idx <- mirnas.mat[,1:3]

# remove annotation for count matrix
mirnas.mat <- mirnas.mat[,4:ncol(mirnas.mat)] # 52


```
   
#### rlog normalization
   
```{r}


###########
# colData #
###########

# all variables in design formula must be columns in colData
# ncol(countData) == nrow(colData)
colData <- data.frame(metadata$condition)
rownames(colData) <- metadata$id
colnames(colData) <- c("condition")



#### make a vector with metadata$id to match with colnames(counts matrix) to filter counts matrix accord. to condition

vector_subset <- gsub("_trimmed.fastq.mirna","",metadata$id)

### subset counts matrix according to condition

mirnas.mat <- mirnas.mat[,vector_subset]

# rlog normalization snoRNAs

dds.mis.cl<- DESeqDataSetFromMatrix(countData =  round(mirnas.mat), colData = colData, design= ~ condition)
rld.mis.cl <- rlog(dds.mis.cl, blind = TRUE)

```

   
     
# IV. Multivariate analysis

## IV.1. Sparse PLS-DA

### sPLS-DA analysis
The PLS-DA model is built on all featuress in X, many of which may be uninformative to characterise the different classes. The sPLS-DA analysis aims to identify a small subset of genes that best discriminate the classes. (http://mixomics.org/case-studies/splsda-srbct/)

    
#### Prepare datasets  
    
     
```{r echo=TRUE, results='hide'}

library(mixOmics)

#### sPLS Discriminant Analysis (sPLS-DA)


# Normalized data 

# access count matrix for C, PM, and M groups
expr.cl <- assay(rld.mis.cl)

### subset counts matrix according to condition

expr.cl <- expr.cl[,metadata$id]

expr.f <- expr.cl


#### Select the 85% features with the highest variance 
#compute variance for feature filtering

var.expr.cl<-apply(expr.cl,1,var)
top.expr.cl<-head(sort(var.expr.cl,decreasing=TRUE),44)

expr.f <- expr.cl

expr.f <- expr.f[which(rownames(expr.f) %in% names(top.expr.cl)),]  


#prepare data for mixOmics
# list of data matrices matching the same samples in rows
expr.f <- t(expr.f)

# create the data set

data <- list(mirna=expr.f)
X <- as.data.frame(data$mirna)

# define the outcome (Y) (phenotype)

Y <- as.factor(metadata$condition)


```
   
   
### Generate the model with all variables
   
```{r}

    myplsda <- plsda(X,Y,ncomp=10)

```
   
   
### Identify the optimal number of components with all variables
    
```{r}

    set.seed(121)
    perf.plsda <- perf(myplsda, validation = "Mfold", folds = 5, progressBar = FALSE, auc = TRUE, nrepeat = 10) 
    
    ncomp = perf.plsda$choice.ncomp
    ncomp = ncomp["BER","centroids.dist"]

```
 
   
Because by definition of LOO there can only be one repeat, it is not possible to test whether there’s significant improvement (but possible with Mfold). You can also look at the perf plot and decide on the number of components.

```{r}

## Plot performance in order to select appropriate ncomp with LOO algorithm


plot(perf.plsda, col = color.mixo(1:3), sd = TRUE,legend.position = "horizontal")


```
   
   
### Tuning the model 

Sparse PLSDA needs keepX argument in order to perform variable selection. This makes to obtain different performance with regard to PLSDA, different stability output.
   
Find number of variables and error according to number of components.
    
    
### Tune sPLS-DA
   
LOO leaves one sample out each time.

```{r}

ncomp = 1
list.keepX <- c(10:44)

set.seed(121)
tune.splsda.res <- tune.splsda(X=X, Y=Y, ncomp = ncomp,  test.keepX = list.keepX, validation = 'loo', progressBar = TRUE, dist = 'centroids.dist', measure = "BER") # loo uses nrepeat (=1)

# error matrix
error <- tune.splsda.res$error.rate
error <- data.frame(error)
# extract minimum error
min.error <- min(error)
# extract min.errors from desired column
    # df <- error[,colfilt]
    # idx <- which(df == min.error)
idx <- which(error == min.error)
# extract numeric name of last minimum error
idx.name <- rownames(error)[idx]
# select.keepX <- as.numeric(idx.name[length(idx.name)])
select.keepX <- as.numeric(idx.name[1])


# select.keepX <- tune.splsda.res$choice.keepX[1:ncomp]
select.keepX 

```

```{r}

ncomp = ncomp
# select.keepX <- tune.splsda.res$choice.keepX[1:ncomp]
    # select.keepX <- tune.splsda.res$choice.keepX[ncomp]


MySPLSDA <- splsda(X = X, Y = Y, ncomp = ncomp, keepX = select.keepX)

selectVar(MySPLSDA,ncomp)

var1 <- selectVar(MySPLSDA,ncomp)$name

vars.annot <- as.numeric(var1)



```

   
#### Identify variables

```{r}


# Filter from annotation vector
mirnas.found <- mirnas.idx[mirnas.idx$id %in% vars.annot,]$ann

save(var1,file= paste(WD,"splsda.vars.Cl.micros_M.C_10.2.RData",sep=""))

write.table(vars.annot, file = paste(WD,"Multivariate_Cl_10.2_M.C_mirnas.txt"), sep="\t")

write.table(mirnas.found, file = paste(WD,"identification_Cl_10.2_M.C_mirnas.txt"), sep="\t")

```
   


##### Plot Loadings sPLSDA

```{r}

png(filename = paste(WD,"Loadings_CL_MC_10_2_miR.png",sep=""), width = 580, height = 460, type="cairo")
plotLoadings(MySPLSDA)
dev.off()

```    



### Evaluate the model with original data  
    
#### Original data is used to generate the model    

```{r}

### Evaluate the model with original data

test.predict <- predict(MySPLSDA, X, dist = "centroids.dist")

prediction <- test.predict$class$centroids.dist[,ncomp] 
confusion.mat = get.confusion_matrix(truth = Y, predicted = prediction)
confusion.mat

# Compute the prediction error

err <- get.BER(confusion.mat)
err

```    

   
   

  
### Evaluate the model with random phenotype data  
    
#### Random phenotype data with n permutations   


```{r}

### Evaluate the model with test data

### apply random sampling
n.permut = 1000
set.seed(121)
Y.rand.rep <- replicate(n.permut,Y[sample(1:20)])

data <- X

```
   
   
```{r}

ncomp = 1
list.keepX <- c(10:44)

##### Generate the model with random phenotypic data

#### FUNCTIONS

# function to tune random models programmatically

tune.fun <- function(f){

### model tuning with LOO  
set.seed(121)
tune.splsda.rand <- tune.splsda(data, f, ncomp = ncomp,  test.keepX = list.keepX, validation = 'loo', progressBar = TRUE, dist = 'centroids.dist', measure = "BER") # loo uses nrepeat (=1)

### max. number of vars with min error 
error <- tune.splsda.rand$error.rate
error <- data.frame(error)
# extract minimum error
min.error <- min(error)
# extract all min.errors identificators
idx <- which(error == min.error)
# extract numeric name of last minimum error
idx.name <- rownames(error)[idx]
skX <- as.numeric(idx.name[1])
#skX <- as.numeric(idx.name[length(idx.name)])
return(list(skX,min.error))
# number of variables to keep from component 1 for each model
}


# function to calculate the error from random models programmatically and to obtain which variables from random models to keep

Y.rand.rep <- as.data.frame(Y.rand.rep)
err.MO <- c()

Perm.fun <- function(f,s){
  for (i in 1:length(f)){
    splsda.res <- splsda(data, as.factor(f[,i]), ncomp = ncomp, keepX = s[i])
    
    # models prediction
    test.pred <- predict(splsda.res,data, dist = "centroids.dist")
    predicted <- test.pred$class$centroids.dist[,ncomp]
    tmp <- get.BER(get.confusion_matrix(truth = as.factor(f[,i]), predicted = predicted))
    err.MO <- c(err.MO,tmp)
}
  
  return(err.MO)
}


```



```{r}


#### APPLY FUNCTIONS

# get all tuning parameters select.keepX
list.tuning <- apply(Y.rand.rep,2,tune.fun)

s.keep <-  sapply(list.tuning, "[[", 1)

tuning.errors <- sapply(list.tuning, "[[", 2)
summary(tuning.errors) 
sum(tuning.errors < min.error)/1000 
sum(tuning.errors <= min.error)/1000 
 

save(list.tuning, s.keep,file=paste(WD,"skeep_Cl.10.2_MC.miRNAs.RData",sep = ""))

# get all errors and variables from random models with permutated Y
err.P <- Perm.fun(Y.rand.rep,s.keep)
summary(err.P) 
sum(err.P < err)/1000 
sum(err.P <= err)/1000 


```    
    
    
   
    
## IV.2. LDA Fisher
     
   
### Generate the model with original phenotype data

```{r}     
     
# Model with original data (Y)

var1 <- c(as.character(var1))
linear <- lda(Y~.,data.frame(data[var1]))
pred <- predict(linear,data.frame(data))$class
pred
table(pred,Y)
err.lda <- get.BER(table(pred,Y))
err.lda#

```

   
   
### Create the functions to evaluate the model programmatically   
     
     
```{r}

# function to calculate the error of random models by LDA Fisher programmatically

var.lda <- list()
var.fun <- function(f,s){
  for (i in 1:length(f)){
    # variables
    splsda.res <- splsda(X = data, Y = as.factor(f[,i]), ncomp = ncomp, keepX = s[i])
    tmp <- selectVar(splsda.res,ncomp)$name
    var.lda[[i]]<- tmp 
  }
return(var.lda)
}


err.l <- c() 
LDAmodel.fun <- function(f){
  for (i in 1:length(f)){
    # LDA Fisher model with random phenotype data
    var.i <- unlist(var.LDA[[i]])
    data <- as.data.frame(X[var.i])
    LDAmodel.rand <- lda(as.factor(f[,i])~.,data)

    # perform prediction
    pred.lda <- predict(LDAmodel.rand,data)$class
    tmp = get.BER(table(pred.lda,as.factor(f[,i])))
    err.l <- c(err.l,tmp)
  }
return(err.l)
}

```     
     

     
### Evaluate the random LDA Fisher model with n (1000) random permutations     
    

```{r}

ncomp = ncomp

var.LDA <- var.fun(Y.rand.rep,s.keep)
err.LDA <- LDAmodel.fun(Y.rand.rep)
summary(err.LDA) # 0.10 # variables are collinear
sum(err.LDA <= err.lda)/1000 
sum(err.LDA < err.lda)/1000 


```
   

## IV.3. QDA Fisher
     
   
### Generate the model with original phenotype data

```{r}     
     
# Model with original data (Y)
data <- X
var1 <- c(as.character(var1))
quadratic <- qda(Y~.,data.frame(data[var1]))
predq <- predict(quadratic,data.frame(data))$class
predq
table(predq,Y)
err.qda <- get.BER(table(predq,Y))
err.qda # error

```
   
   
### Create the functions to evaluate the model programmatically   
     
     
```{r}

# function to calculate the error of random models by QDA Fisher programmatically

err.q <- c() 
QDAmodel.fun <- function(f){
  for (i in 1:length(f)){
    # LDA Fisher model with random phenotype data
    var.i <- unlist(var.LDA[[i]])
    data <- as.data.frame(X[var.i])
    QDAmodel.rand <- qda(as.factor(f[,i])~.,data)

    # perform prediction
    pred.qda <- predict(QDAmodel.rand,data)$class
    tmp = get.BER(table(pred.qda,as.factor(f[,i])))
    err.q <- c(err.l,tmp)
  }
return(err.q)
}

```     
     

     
### Evaluate the random LDA Fisher model with n (1000) random permutations     
    

```{r}

ncomp = ncomp

err.QDA <- LDAmodel.fun(Y.rand.rep)
summary(err.QDA) # 0.146 # variables are collinear


```


## Heatmap

```{r}

library(viridis) 

mat<- expr.cl[var1,]

# Use shorter names for heatmap

sample.name <- gsub("_trimmed.fastq.mirna","",metadata$id)
sample.name <- gsub("short_","",sample.name)


colnames(mat) <- sample.name

colData <- data.frame(metadata$condition)
rownames(colData) <- sample.name
colnames(colData) <- c("condition")

mat.Cl.miR.MC <- mat



pheatmap.Cl.miR.MC <- pheatmap(mat,scale = 'row', show_colnames = TRUE, show_rownames =FALSE,annotation_col = colData, legend=TRUE,cluster_rows=FALSE, color=hcl.colors(50, "viridis"),main="SeqCluster miRNAs M vs C")

MySPLSDA.Cl.miR.MC <- MySPLSDA
var1_MC_cl_miRNA <- var1







```
