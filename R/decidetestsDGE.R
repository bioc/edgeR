## decideTests for edgeR test objects

decideTests.DGEExact <- function(object,adjust.method="BH",p.value=0.05,lfc=0,...)
#	Accept or reject genewise hypothesis tests from exactTest().
#	Created 17 April 2017. Last modified 3 Dec 2026.
{
	logFC <- object$table$logFC
	comparison <- paste0(object$comparison[2],"-",object$comparison[1])
	.decideTestsDGESingle(object=object,adjust.method=adjust.method,p.value=p.value,lfc=lfc,logFC=logFC,comparison=comparison)
}

decideTests.DGELRT <- function(object,adjust.method="BH",p.value=0.05,lfc=0,...)
#	Accept or reject genewise hypothesis tests from glm functions.
#	Created 17 April 2017. Last modified 3 Dec 2026.
{
	coef.col <- grep("^logFC",colnames(object$table)) # NB glms
	if(!length(coef.col)) coef.col <- grep("^logOR",colnames(object$table)) # binomial glms
	logFC <- object$table[,coef.col]
	if(length(coef.col) > 1L) {
		comparison <- paste(object$comparison,collapse=".")
		.decideTestsDGEMultiple(object=object,adjust.method=adjust.method,p.value=p.value,lfc=lfc,logFC=logFC,comparison=comparison)
	} else {
		.decideTestsDGESingle(object=object,adjust.method=adjust.method,p.value=p.value,lfc=lfc,logFC=logFC)
	}
}

.decideTestsDGESingle <- function(object,adjust.method="BH",p.value=0.05,lfc=0,logFC=NULL,comparison=NULL)
#	Accept or reject genewise hypothesis tests for a single contrast.
#	edgeR team. Original author was Davis McCarthy.
#	Created 15 Aug 2010. Last modified 3 Dec 2026.
{
#	Apply multiple testing
	p <- object$table$PValue
	p <- p.adjust(p, method=adjust.method)
	isDE <- as.integer(p < p.value)

#	Extract logFC
	if(is.null(logFC)) {
		logFC <- object$table$logFC # NB GLMs
		if(is.null(logFC)) logFC <- object$table$logOR # binomial GLMs
		if(is.null(logFC)) stop("logFC not found when a single contrast test was expected")
	}

#	Apply directionality and lfc threshold
	isDE[isDE & logFC<0] <- -1L
	SmallFC <- (abs(logFC) < lfc)
	isDE[SmallFC] <- 0L

#	Assemble TestResults object
	isDE <- matrix(isDE, ncol=1)
	row.names(isDE) <- row.names(object)
	if(is.null(comparison)) comparison <- object$comparison
	colnames(isDE) <- comparison

#	Record possible values
	attr(isDE,"levels") <- c(-1L,0L,1L)
	attr(isDE,"labels") <- c("Down","NotSig","Up")

	new("TestResults", isDE)
}

.decideTestsDGEMultiple <- function(object,adjust.method="BH",p.value=0.05,lfc=0,logFC=NULL,comparison=NULL)
#	Accept or reject genewise hypothesis tests for multiple contrasts.
#	edgeR team. Original author was Davis McCarthy.
#	Created 15 Aug 2010. Last modified 3 Dec 2026.
{
#	Apply multiple testing
	p <- object$table$PValue
	p <- p.adjust(p, method=adjust.method)
	isDE <- as.integer(p < p.value)

#	With multiple contrasts, apply lfc threshold to maximum logFC
	if(lfc>0) {
		if(is.null(logFC)) {
			coef.col <- grep("^logFC",colnames(object$table)) # NB glms
			if(!length(coef.col)) coef.col <- grep("^logOR",colnames(object$table)) # binomial glms
			logFC <- object$table[,coef.col]
		}
		SmallFC <- rowSums(abs(logFC) >= lfc) == 0
		isDE[SmallFC] <- 0L
	}

#	Assemble TestResults object
	isDE <- matrix(isDE, ncol=1)
	row.names(isDE) <- row.names(object)
	if(is.null(comparison)) comparison <- paste(rev(object$comparison),collapse=".")
	colnames(isDE) <- comparison

#	Record possible values
	attr(isDE,"levels") <- c(0L,1L)
	attr(isDE,"labels") <- c("NotSig","Sig")

	new("TestResults", isDE)
}
