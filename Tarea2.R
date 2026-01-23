
###############################################################
## Biología Molecular de Sistemas 2017                       ##
## Grado en Bioquímica                                       ##         
## Universidad de Sevilla                                    ##
##                                                           ##
## Unidad 3. Construcción y Análisis de Redes Biológicas     ##
##                                                           ##
## Profs. Francisco J. Romero-Campero fran@us.es             ##
###############################################################


## Paso 1: Análisis de datos transcriptómicos masivos. Selección de genes expresados de
##         forma diferencial de acuerdo a un criterio que combine un cambio del factor de 
##         proporcionalidad o fold-change de 2 y un p-valor de 0.01

library(affy)

microarrays <- ReadAffy(verbose=TRUE)  #Se pone verbose para que te salgan todas las muestras de tu carpeta.
microarrays

#Normalización
microarray.data <- rma(microarrays) #Separa el ruido de lo que tiene significado biológico

#Extraemos los niveles de expresión
expression.level <- exprs(microarray.data)
head(expression.level)
dim(expression.level)

sampleID <- c("WT.1", "WT.2", "uri.1", "uri.2", "WT_Fe.1", "WT_Fe.2", "uri_Fe.1", "uri_Fe.2")
colnames(expression.level) <- sampleID
head(expression.level)

#Calculamos la expresion media de cada muestra
WT <- (expression.level[,"WT.1"] + expression.level[,"WT.2"])/2
WT_Fe <- (expression.level[,"WT_Fe.1"] + expression.level[,"WT_Fe.2"])/2
uri <- (expression.level[,"uri.1"] + expression.level[,"uri.2"])/2
uri_Fe <- (expression.level[,"uri_Fe.1"] + expression.level[,"uri_Fe.2"])/2

mean.expression <- matrix(c(WT,WT_Fe,uri,uri_Fe),nrow=4,ncol=length(WT),byrow=TRUE)
colnames(mean.expression) <- names(WT)
rownames(mean.expression) <- c("WT","WT_Fe","uri","uri_Fe")

head(mean.expression)


#Se pone byrow=TRUE para cambiar las columnas que seran los genes y las filas las condiciones.

#Expresion diferencial#
library(limma)

experiment.design <- model.matrix(~ -1+factor(c(1,1,2,2,3,3,4,4)))
colnames(experiment.design) <- c("WT","WT_Fe","uri","uri_Fe")

fit <- lmFit(expression.level, experiment.design)

fit

#Tenemos que hacer más comparaciones, control frente a todas las condiciones es suficiente
contrast.matrix <- makeContrasts(WT_Fe-WT, uri-WT, uri_Fe-WT, levels=c("WT","WT_Fe","uri","uri_Fe"))

contrast.matrix
fit2 <- contrasts.fit(fit, contrast.matrix)
ebayes <- eBayes(fit2)

WT_Fe.control <- topTable(ebayes, number=22810,coef=1,sort.by="logFC")  #Coef=1 se refiere a la comparación en cuestion.
head(WT_Fe.control)

#Segunda funcion: Hace un bucle for que te guarda todos los activados y reprimidos para cada comparacion, te hace todas a la vez
DEG.selection <- function(processed.data,number.comparisons,number.genes,fold.change.threshold,log.pvalue.threshold)
{
  
  ## Initialize an empty character vector
  DEGs <- character()
  
  ## For loop to go through all the comparisons
  for(i in 1:number.comparisons)
  {
    ## Generate table with differential expression information
    DEGs.partial <- topTable(processed.data, number=number.genes,coef=i)
    ## Extract fold-change, q-value exponent and probe names form DE information
    fold.change <- DEGs.partial[["logFC"]]
    log.p.value <- -log10(DEGs.partial[["adj.P.Val"]])
    probe.names <- rownames(DEGs.partial)
    
    ## Determine activated genes as those exceeding the fold change threshold with the given statistical significance
    activated <- (fold.change > fold.change.threshold) & (log.p.value > log.pvalue.threshold)
    ## Determine activated genes as those exceeding the fold change threshold with the given statistical significance
    inhibited <- (fold.change < - fold.change.threshold) & (log.p.value > log.pvalue.threshold)
    
    ## Extract probe names for activated and inhibited genes
    activated.genes <- probe.names[activated]
    inhibited.genes <- probe.names[inhibited]
    
    ## Add the activated and inhibited genes in the current comparison to the accumulator of DEGs
    DEGs <- c(DEGs, activated.genes, inhibited.genes)
  }
  
  ## Output the accumulator of DEGs after removing repetitions
  return(unique(DEGs))
}

diff.expr.genes <- DEG.selection(processed.data=ebayes,number.comparisons=3,number.genes=22810,fold.change.threshold=1,log.pvalue.threshold=1)
length(diff.expr.genes)
diff.expr.genes

## Extraemos los niveles de expresión de los genes expresados de forma diferencial. Solo extraemos las filas que corresponden a los genes expresados de forma diferencial
diff.expr <- mean.expression[,diff.expr.genes]
dim(diff.expr)
diff.expr
#4 Numero de condiciones y 1279 numero de genes expresados diferencialmente. Tenemos la matriz mean expresion con DEG (genes expresados diferencialmente)
#Ahora calculamos la matriz de correlacion, enfretamos gen con gen y vemos la correlacion, el gen consigo mismo se correlacionará máximo.



## Paso 2: Análisis de la correlación entre los perfiles de expresión génicos.
## Calcula la matriz de correlación entre los perfiles de los DEGs del paso anterior.

gene.correlation<-cor(diff.expr)
dim(gene.correlation)
gene.correlation[1:3,1:3]

## Paso 3: Construcción de la red, determinación de la matriz de adyacencia. 

library(igraph)

thresholds <- seq(from=0.70,to=0.99,by=0.01)
mean.connectivities <- vector(length=length(thresholds))
scale.free.R2 <- vector(length=length(thresholds))


## Go through all the correlation thresholds
for(i in 1:length(thresholds))
{
  print(thresholds[i])
  ## Construct the network corresponding to the current threshold being checked
  ## Adjacency matrix
  current.adjacency <- (gene.correlation > thresholds[i] & gene.correlation < 1) 
  ## Network
  threshold.network <- graph.adjacency(current.adjacency, mode="undirected")
  
  ## Compute node degrees
  node.degrees <- degree(threshold.network)
  
  ## Keep track of the mean connectivity or mean node degree of the current network
  mean.connectivities[i] <- mean(node.degrees)
  
  ## Check scale free property
  h <- hist(node.degrees)
  ## Compute degree frequencies
  degree.frequencies <- table(node.degrees)
  ## Determine linear regression for logarithmic transformed degree frequencies
  lm.r <- lm(log10(as.numeric(names(degree.frequencies[-1]))) ~ log10(degree.frequencies[-1]))
  ## Extract R squared as a measure of adjustment to the scale free property
  s.lm <- summary(lm.r)
  scale.free.R2[i] <- s.lm[["adj.r.squared"]]
}

plot(thresholds,mean.connectivities,type="o",col="red",lwd=3,xlab="Correlation Threshold",ylab="Mean connectivity")
plot(thresholds,scale.free.R2,type="o",col="blue",lwd=3,xlim=c(0.7,1),xlab="Correlation Threshold",ylab="Scale Free Model Fit (R²)")
names(mean.connectivities) <- thresholds
names(scale.free.R2) <- thresholds
mean.connectivities
scale.free.R2

##En mean conectivities vemos cual es el threshold que está más cerca de 10 (pero por encima suya).
#En nuestro caso es en 0.99 que da 33,989


adjacency.099 <- (gene.correlation > 0.99) & (gene.correlation < 1)
gene.coexpression.network <- graph.adjacency(adjacency.099, mode="undirected")

write.graph(gene.coexpression.network,file="ath_gene_coexpression_network.gml",format="gml")

## Para leer una red en formato gml
gene.coexpression.network <- read.graph(file="ath_gene_coexpression_network.gml",format="gml")

gene.coexpression.network


#######################################
## Estudio de la topología de la red ##
#######################################

## Distribución del grado de los nodos, ajuste a una red libre de escala


network.degree.distribution <- degree.distribution(gene.coexpression.network)
fit.scale.free <- power.law.fit(network.degree.distribution)
fit.scale.free[["KS.p"]]

## Ho: Red libre de escala
## H1: Red no libre de escala

#Obtenemos un p-valor de 0,308 cercano a 1 por tanto no se rechaza la hipótesis nula y se asume
#que la distribucion del grado de los nodos se ajusta a una potencial negativa, y por tanto, es
#es una red libre de escala.


network.degrees <- degree(gene.coexpression.network)
network.degrees
degree.histogram <- hist(network.degrees,freq=FALSE,col="blue",xlab="Node degree", ylab="Probability",main="Degree distribution")


## Con el histograma se puede intuir que la red es libre de escala.


#Otra forma de determinar si nuestra red es libre de escala es a través de la regresión lineal.

# Calculo del grado de los nodos
network.degrees <- degree(gene.coexpression.network)
# Calculo de la frecuencia absoluta del grado de los nodos
degree.frequencies <- table(network.degrees)
# Eliminamos nodos con grado 0 para poder aplicar log10
degree.frequencies.no.0 <- degree.frequencies[-1]

# Transformación logar??tmica
log10.degrees.frequencies <- log10(degree.frequencies.no.0)
log10.node.degrees <- log10(as.numeric(names(degree.frequencies.no.0)))

# Regresión lineal
lm.r <- lm(log10.degrees.frequencies ~ log10.node.degrees)
summary(lm.r)

## Ho: Red no libre de escala
## H1: Red libre de escala
## Se tiene un pvalor bajo (< 2.2e-16), por lo que se acepta la hipotesis nula y podemos decir que la red es libre de escala.


## Identificación de los hubs y generación de los ficheros de atributos, txt y html.
network.hub.scores <- hub.score(gene.coexpression.network)
hub.score.attributes <-network.hub.scores[["vector"]]

write.table(hub.score.attributes,file="hub_score_attributes.txt",quote=FALSE,col.names = FALSE)

quatile.095 <- quantile(hub.score.attributes,prob=0.95)

hubs.values <- hub.score.attributes[hub.score.attributes > quatile.095]
hubs.names <- names(hubs.values)
length(hubs.names)

#NO CALCULEMOS HUB POR HUB.SCORE SINO POR DEGREE. Calculamos percentil 85 al network.degree
#Definimos como hubs a los nodos que tienen grados por encima del 85%
degree.threshold <-quantile(x = network.degrees, prob= 0.85)
hubs.identification <- network.degrees
which(hubs.identification> degree.threshold)

hubs.identification[network.degrees > degree.threshold] <- 1
hubs.identification[network.degrees <= degree.threshold] <- 0

hubs.identification
write.table(hubs.identification, file="hubs_network.tsv", sep="\t", quote=FALSE)


library(annaffy)


hubs.table <- aafTableAnn(hubs.names, "ath1121501.db", aaf.handler())
saveHTML(hubs.table, file="hubs_table.html")
saveText(hubs.table, file="hubs_table.txt")


## Coeficiente medio de agrupamiento, longitud media de camino mínimo y ajuste a red de 
## mundo pequeño
network.clustering.coefficient <- transitivity(gene.coexpression.network,type="global")

network.clustering.coefficient

average.path.length(gene.coexpression.network, directed=FALSE)

## Evaluamos la variable para comprobar el número de nodos y aristas de la red.
gene.coexpression.network

## En cada paso se añade un nuevo nodo por lo tanto en promedio en cada paso deberíamos
## añadir el siguiente número de aristas numero_de_aristas/numero_de_nodos
21736/1279

## Ya se deben añadir un número entero de aristas redondeamos a la baja, añadimos todos los nodos
## menos el último y en el último paso al introducir el último nodo añadimos le resto de aristas.
21736/16


21736 - 1278*16
sum(c(rep(16,1278),1288))

#Debemos añadir 16 aristas en los primeros 1278 pasos y 1288 aristar en el último paso.

## Generamos grafos aleatorios y calculamos su coeficiente de agrupamiento medio
number.of.added.edges <- c(rep(16,1278),1288) 
random.scale.free.graph <- barabasi.game(n=1279,out.seq=number.of.added.edges,directed=FALSE)
transitivity(random.scale.free.graph)

clustering.coefficients <- vector(length=1000)

for(i in 1:1000)
{
  print(i)
  random.scale.free.graph <- barabasi.game(n=1279,out.seq=number.of.added.edges,directed=FALSE)
  clustering.coefficients[i] <- transitivity(random.scale.free.graph)
}

sum(clustering.coefficients > network.clustering.coefficient) / 1000

#En nuestro caso, el p-valor obtenido es 0, lo que quiere decir que no hay ninguna red aleatoria libre de
#escala que tenga un clustering coefficient mayor que la red original por lo que se asume que nuestra red es
#de mundo pequeño.


node.transitivity <- transitivity(gene.coexpression.network,type = "local",isolates = "zero")

names(node.transitivity) <- names(V(gene.coexpression.network))
write.table(node.transitivity,file="node_transitivity.txt",quote=FALSE,col.names = FALSE)


####################################################
## Paso 6: Análisis de agrupamiento (clustering). ##
####################################################


library("cluster")

## La identificación de clústeres o grupos de elementos se basa en una medida de similitud.
## La medida de similitud seleccionada en este estudio es 1 - correlacion
similarity.matrix <- 1 - gene.correlation


## La función hclust usando la matriz de similitudes como distancias y el método promedio
## para recalcular distancias calcula el clustering jerárquico.
hierarchical.clustering <- hclust(as.dist(similarity.matrix),method="average")

## La función cutree permite cortar el árbol generado en el clustering jerárquico a distintas
## alturas para producir distintos números de clústeres.
hclust.2 <- cutree(hierarchical.clustering,k=2)
hclust.3 <- cutree(hierarchical.clustering,k=3)
hclust.4 <- cutree(hierarchical.clustering,k=4)
hclust.5 <- cutree(hierarchical.clustering,k=5)
hclust.6 <- cutree(hierarchical.clustering,k=6)
hclust.7 <- cutree(hierarchical.clustering,k=7)
hclust.8 <- cutree(hierarchical.clustering,k=8)
hclust.9 <- cutree(hierarchical.clustering,k=9)
hclust.10 <- cutree(hierarchical.clustering,k=10)

## La función pam usa la matriz de similitudes como distancias para determinar clústeres
## según el método de partición entorno a medoides.
pam.2 <- pam(as.dist(similarity.matrix),k=2,diss=TRUE)
pam.3 <- pam(as.dist(similarity.matrix),k=3,diss=TRUE)
pam.4 <- pam(as.dist(similarity.matrix),k=4,diss=TRUE)
pam.5 <- pam(as.dist(similarity.matrix),k=5,diss=TRUE)
pam.6 <- pam(as.dist(similarity.matrix),k=6,diss=TRUE)
pam.7 <- pam(as.dist(similarity.matrix),k=7,diss=TRUE)
pam.8 <- pam(as.dist(similarity.matrix),k=8,diss=TRUE)
pam.9 <- pam(as.dist(similarity.matrix),k=9,diss=TRUE)
pam.10 <- pam(as.dist(similarity.matrix),k=10,diss=TRUE)


## La función silhouette nos permite calcular la silueta de un clustering que sirve de medida
## para la bondad de dicho clustering.
sil2 <- silhouette(hclust.2,dist=similarity.matrix)
sil3 <- silhouette(hclust.3,dist=similarity.matrix)
sil4 <- silhouette(hclust.4,dist=similarity.matrix)
sil5 <- silhouette(hclust.5,dist=similarity.matrix)
sil6 <- silhouette(hclust.6,dist=similarity.matrix)
sil7 <- silhouette(hclust.7,dist=similarity.matrix)
sil8 <- silhouette(hclust.8,dist=similarity.matrix)
sil9 <- silhouette(hclust.9,dist=similarity.matrix)
sil10 <- silhouette(hclust.10,dist=similarity.matrix)

plot(sil3,border="blue")

hclust.sil.values <- c(summary(sil2)[["avg.width"]],summary(sil3)[["avg.width"]],summary(sil4)[["avg.width"]],summary(sil5)[["avg.width"]],summary(sil6)[["avg.width"]],summary(sil7)[["avg.width"]],summary(sil8)[["avg.width"]],summary(sil9)[["avg.width"]],summary(sil10)[["avg.width"]])

sil2 <- silhouette(pam.2)
sil3 <- silhouette(pam.3)
sil4 <- silhouette(pam.4)
sil5 <- silhouette(pam.5)
sil6 <- silhouette(pam.6)
sil7 <- silhouette(pam.7)
sil8 <- silhouette(pam.8)
sil9 <- silhouette(pam.9)
sil10 <- silhouette(pam.10)

pam.sil.values <- c(summary(sil2)[["avg.width"]],summary(sil3)[["avg.width"]],summary(sil4)[["avg.width"]],summary(sil5)[["avg.width"]],summary(sil6)[["avg.width"]],summary(sil7)[["avg.width"]],summary(sil8)[["avg.width"]],summary(sil9)[["avg.width"]],summary(sil10)[["avg.width"]])

## Representamos para los dos métodos de clustering, jerárquico y pam, y para diferentes números
## de clústeres la silueta correspondiente para elegir la mejor combinación de método de 
## clustering y número de clústeres.
plot(2:10,pam.sil.values,type="o",col="blue",pch=0,ylim=c(0.3,0.8),xlab="Number of clusters",ylab="Silhouette",lwd=3)
lines(2:10,hclust.sil.values,type="o",col="red",pch=1,xlab="",ylab="",lwd=3)
legend("topright",legend=c("PAM","HCLUST"),col=c("blue","red"),pch=c(0,1),lwd=3)

## Visualización de clústeres
pam.2[["clustering"]]

clustering.pam.2 <- pam.2[["clustering"]]
write.table(clustering.pam.2,file="pam_2.txt", quote=F, sep = "\t")


library(annaffy)

cluster1.pam2 <- names(which(pam.2[["clustering"]] == 1))
cluster2.pam2 <- names(which(pam.2[["clustering"]] == 2))


cluster1.pam2.table <- aafTableAnn(cluster1.pam2, "ath1121501.db", aaf.handler())
cluster2.pam2.table <- aafTableAnn(cluster2.pam2, "ath1121501.db", aaf.handler())


saveHTML(cluster1.pam2.table, file="cluster_1_annotation.html")
saveHTML(cluster2.pam2.table, file="cluster_2_annotation.html")

saveText(cluster1.pam2.table, file="cluster_1_annotation.txt")
saveText(cluster2.pam2.table, file="cluster_2_annotation.txt")


#Podemos calcular los niveles de expresión de los genes de estos clústeres y compararlos entre sí en uno o varios gráficos:

expr.cluster1.pam2 <- diff.expr[,cluster1.pam2]
expr.cluster2.pam2 <- diff.expr[,cluster2.pam2]


mean.profile.cluster1.pam2 <- rowMeans(expr.cluster1.pam2)
mean.profile.cluster2.pam2 <- rowMeans(expr.cluster2.pam2)


plot(mean.profile.cluster1.pam2,type="o",col="blue",ylim=c(7,10),xlab="Time",ylab="Expression Level",lwd=3,pch=0,main="Clusters 1 and 2")
lines(mean.profile.cluster2.pam2,type="o",col="red",lwd=3,pch=1)
legend("topright",legend=c("Cluster 1","Cluster 2"),col=c("blue","red"),pch=c(0,1),lwd=3)



