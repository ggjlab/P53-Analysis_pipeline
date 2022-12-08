runDiffusionMapsExtension_correct<-function (obj1, obj2, input.mat = "pmat") 
{
  message("Epoch: checking the inputs ...")
  if (missing(obj1) || missing(obj2)) {
    stop("obj1 or obj2 is missing")
  }
  else {
    if (!is(obj1, "snap") || !is(obj2, "snap")) {
      stop("obj1 or obj2 is not a snap obj")
    }
  }
  if ((x = nrow(obj1@smat@dmat)) == 0L) {
    stop("run diffusion maps 'runDiffusionMaps' to obj1 first!")
  }
  if ((x = nrow(obj1@jmat@nmat)) == 0L) {
    stop("run diffusion maps 'runDiffusionMaps' to obj1 first!")
  }
  
  if (input.mat == "bmat") {
    data.use.ref = obj1@bmat
    peak.use.ref = obj1@feature
  }
  else if (input.mat == "pmat") {
    data.use.ref = obj1@pmat
    peak.use.ref = obj1@peak
  }
  else {
    stop("input.mat does not exist in obj1")
  }
  if ((x = nrow(data.use.ref)) == 0L) {
    stop("input matrix is empty")
  }
  else {
    if ((x = max(data.use.ref)) > 1L) {
      stop("input.mat is not a binary matrix")
    }
  }
  if (any(Matrix::rowSums(data.use.ref) == 0)) {
    stop("input matrix contains empty rows, remove empty rows first")
  }
  peak.use.ref.df = as.data.frame(peak.use.ref)
  peak.use.ref$name = paste(peak.use.ref.df[, 1], paste(peak.use.ref.df[, 
                                                                        2], peak.use.ref.df[, 3], sep = "-"), sep = ":")
  rm(peak.use.ref.df)
  if (input.mat == "bmat") {
    data.use.qry = obj2@bmat
    peak.use.qry = obj2@feature
  }
  else if (input.mat == "pmat") {
    data.use.qry = obj2@pmat
    peak.use.qry = obj2@peak
  }
  else {
    stop("input.mat does not exist in obj2")
  }
  if ((x = nrow(data.use.qry)) == 0L) {
    stop("input matrix is empty")
  }
  else {
    if ((x = max(data.use.qry)) > 1L) {
      stop("input.mat is not a binary matrix")
    }
  }
  if (any(Matrix::rowSums(data.use.qry) == 0)) {
    stop("input matrix contains empty rows, remove empty rows first")
  }
  peak.use.qry.df = as.data.frame(peak.use.qry)
  peak.use.qry$name = paste(peak.use.qry.df[, 1], paste(peak.use.qry.df[, 
                                                                        2], peak.use.qry.df[, 3], sep = "-"), sep = ":")
  rm(peak.use.qry.df)
  if (any(peak.use.qry$name != peak.use.ref$name)) {
    stop("the column of cell matrix for obj1 and obj2 do not match")
  }
  message("Epoch: computing jaccard similarity matrix ...")
  .normOVE <- function(p1, p2){
  pp = tcrossprod(p1, p2);
  ss = matrix(rep(p1,each=length(p2)), ncol=length(p2), byrow=TRUE) +  matrix(rep(p2, each=length(p1)), ncol=length(p2), byrow=FALSE)
  ee = pp/(ss - pp)
  return(ee)	
}
  normJaccard <- function(obj, beta0, beta1, beta2){
  b1.te = obj@jmat@p1;
  b2.te = obj@jmat@p2;
  jmat.te = obj@jmat@jmat;
  emat.te = .normOVE(b1.te, b2.te);
  preds = beta0 + beta1 * emat.te + beta2 * (emat.te ** 2);
  nmat.te = jmat.te/preds;
  obj@jmat@nmat = nmat.te;
  obj@jmat@norm = TRUE;
  rm(jmat.te);
  rm(emat.te);
  rm(nmat.te);
  rm(preds);
  return(obj);
}

runJaccard2 <- function(
  obj1,
  obj2,
  input.mat=c("bmat", "pmat", "gmat")
){	
  calJaccard <- function(X_i, X_j){
    A = Matrix::tcrossprod(X_i, X_j);
    bi = Matrix::rowSums(X_i);
    bj = Matrix::rowSums(X_j);
    jmat = as.matrix(A / (replicate(ncol(A), bi) + t(replicate(nrow(A), bj)) - A));
    rm(A);
    rm(bi);
    rm(bj);
    gc();	
    return(jmat);				
  }
  
  input.mat = match.arg(input.mat);	
  if(input.mat == "bmat"){
    data.use1 = obj1@bmat;
    data.use2 = obj2@bmat;
  }else if(input.mat == "pmat"){
    data.use1 = obj1@pmat;
    data.use2 = obj2@pmat;
  }else if(input.mat == "gmat"){
    data.use1 = obj1@gmat;
    data.use2 = obj2@gmat;
  }
  
  obj1@jmat@jmat = calJaccard(data.use1, data.use2);
  obj1@jmat@p1 = Matrix::rowMeans(data.use1);
  obj1@jmat@p2 = Matrix::rowMeans(data.use2);
  obj1@jmat@norm = FALSE;
  obj1@jmat@nmat = matrix(0,0,0);
  obj1@jmat@input.mat = input.mat;
  return(obj1);
}
  obj2 = runJaccard2(obj2, obj1, input.mat = input.mat)
  message("Epoch: performing normalization ...")
  obj2 = normJaccard(obj2, obj1@regModel[1], obj1@regModel[2], 
                     obj1@regModel[3])
  nmat.cutoff = max(obj1@jmat@nmat)
  obj2@jmat@nmat[obj2@jmat@nmat > nmat.cutoff] = nmat.cutoff
  message("Epoch: projecting query cells to the reference ...")
  runEigDecompExd <- function(obj1, obj2){
    # obj1 is reference cells
    # obj2 is query cells
    nmat1 = obj1@jmat@nmat;
    diag(nmat1) = 0;
    norm_p1 = nmat1
    d_norm1 <- Matrix::rowSums(norm_p1);
    d_rot1 <- Diagonal(x = d_norm1 ^ -.5);
    trans_p = obj2@jmat@nmat;
    norm_p = trans_p
    d_new <- Matrix::rowSums(trans_p, na.rm = TRUE)
    d_norm_new <- Matrix::rowSums(norm_p)
    d_rot_new <- Diagonal(x = d_norm_new ^ -.5)
    M_new <- d_rot_new %*% norm_p %*% d_rot1
    obj2@smat@dmat = as.matrix(t(t(M_new %*% obj1@smat@dmat) / obj1@smat@sdev));
    obj2@smat@sdev = obj1@smat@sdev;
    rm(d_norm1);
    rm(d_rot1);
    rm(trans_p);
    rm(d_norm_new);
    rm(M_new);
    gc();
    return(obj2);
  }
  
  obj2 = runEigDecompExd(obj1, obj2)
  message("Epoch: Done")
  if (input.mat == "bmat") {
    obj2@bmat = data.use.qry
    obj2@feature = peak.use.qry
  }
  else if (input.mat == "pmat") {
    obj2@pmat = data.use.qry
    obj2@peak = peak.use.qry
  }
  return(obj2)
}
