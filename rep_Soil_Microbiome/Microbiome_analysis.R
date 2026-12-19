# Settings and packages
options(stringsAsFactors=FALSE, contrasts=c("contr.treatment", "contr.poly"))
SEED <- 20261219L
N_PERM <- 9999L
N_RARE <- 100L
MC_SAMPLES <- 128L
MIN_PREVALENCE <- 2L
MIN_TOTAL <- 10L
TOP_FAMILY <- 12L
TOP_GENUS <- 12L
EXPORT_TIFF <- TRUE
required <- c("vegan","permute","ggplot2","patchwork","ALDEx2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop("Missing packages: ",paste(missing,collapse=", "),". Run 00_install_packages.R first.")
suppressPackageStartupMessages({library(vegan);library(permute);library(ggplot2);library(patchwork)})
args <- commandArgs(trailingOnly=FALSE)
script <- grep("^--file=",args,value=TRUE)
if(length(script)) setwd(dirname(normalizePath(sub("^--file=","",script[1]))))
if(!dir.exists("Input") && requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable()) {
  path <- rstudioapi::getSourceEditorContext()$path
  if(nzchar(path)) setwd(dirname(path))
}
if(!dir.exists("Input")) stop("Set working directory to the kit directory (containing Input/).")
OUT <- "Output"
folders <- c("00_Quality_control","01_Taxonomic_composition","02_Alpha_diversity","03_Beta_diversity","04_PERMANOVA_PERMDISP","05_Differential_abundance","06_Targeted_taxa","07_Final_figures","08_Supplementary_tables","09_Sensitivity")
for(f in folders) dir.create(file.path(OUT,f),recursive=TRUE,showWarnings=FALSE)
writeLines("INCOMPLETE: run started; final status written only after all analyses finish.",file.path(OUT,"RUN_STATUS.txt"))
writeLines(capture.output(sessionInfo()),file.path(OUT,"00_Quality_control","sessionInfo_start.txt"))
G <- c("T0_NOI","T0_MIX","Tf_WW_NOI","Tf_WW_MIX","Tf_WS_NOI","Tf_WS_MIX")
GROUP_COL <- setNames(c("#4CB0E8","#FFFA00","#06BA39","#CBAFC5","#00567B","#FFB300"),G)
GROUP_LABEL <- setNames(c("T0 NOI","T0 MIX","Tf WW-NOI","Tf WW-MIX","Tf WS-NOI","Tf WS-MIX"),G)
PHY_COL <- c(Proteobacteria="#8DD3C7",Actinobacteriota="#F5FBB4",Bacteroidota="#C8C5D3",Verrucomicrobiota="#EB8E8B",Acidobacteriota="#A9A0B2",Firmicutes="#C8B291",Chloroflexi="#D8C965",Myxococcota="#D1D69C",Patescibacteria="#F0D1E1",Gemmatimonadota="#D1C2D2",Planctomycetota="#BE91BE",Bdellovibrionota="#D0EBBD",Unclassified="#E7E7E7",Other="#CCCCCC")
RANKS <- c("Kingdom","Phylum","Class","Order","Family","Genus","Species")
PANEL_GROUPS <- list(a=G[1:2],b=G[3:6],c=G[c(1,3,5)],d=G[c(2,4,6)])
PANEL_NAMES <- c(a="T0: inoculation",b="Tf: inoculation x water regime",c="NOI: temporal patterns (descriptive)",d="MIX: temporal patterns (descriptive)")
CONTRASTS <- data.frame(Contrast=c("T0_MIX_vs_NOI","Tf_WW_MIX_vs_NOI","Tf_WS_MIX_vs_NOI","Tf_NOI_WS_vs_WW","Tf_MIX_WS_vs_WW"),A=G[c(1,3,5,3,4)],B=G[c(2,4,6,5,6)])
write_out <- function(x,folder,name) write.csv(x,file.path(OUT,folder,paste0(name,".csv")),row.names=FALSE,na="")
read_tsv <- function(file) read.delim(file,check.names=FALSE,comment.char="",quote="",na.strings=character(),stringsAsFactors=FALSE)
fill_bind <- function(xs) {
  xs <- Filter(function(x) !is.null(x)&&nrow(x)>0,xs)
  if(!length(xs)) return(data.frame())
  cols <- unique(unlist(lapply(xs,names)))
  xs <- lapply(xs,function(x){for(nm in setdiff(cols,names(x))) x[[nm]]<-NA; x[,cols,drop=FALSE]})
  do.call(rbind,xs)
}
se <- function(x) if(length(x)>1) sd(x)/sqrt(length(x)) else NA_real_
pretty_group <- function(g) unname(GROUP_LABEL[as.character(g)])

# Input and quality control
qc_load <- function(sp) {
  ctab <- read_tsv(file.path("Input",paste0(sp,"_ASV_counts.tsv")))
  tax <- read_tsv(file.path("Input",paste0(sp,"_taxonomy.tsv")))
  m_all <- read_tsv(file.path("Input",paste0(sp,"_metadata.tsv")))
  ds <- read_tsv(file.path("Input",paste0(sp,"_denoising_stats.tsv")))
  stopifnot(!anyDuplicated(ctab$ASV_ID),!anyDuplicated(tax$ASV_ID),!anyDuplicated(m_all$SampleID),setequal(ctab$ASV_ID,tax$ASV_ID),all(RANKS %in% names(tax)))
  m <- m_all[m_all$Include=="yes",,drop=FALSE]
  stopifnot(setequal(names(ctab)[-1],m$SampleID),setequal(ds$SampleID,m$SampleID),!anyDuplicated(ds$SampleID),!anyDuplicated(m$BMR_ID))
  stopifnot(all(m$Group %in% G),all(m$Time %in% c("T0","Tf")),all(m$Treatment %in% c("NOI","MIX")),all(m$Regime[m$Time=="T0"]=="Pre-stress"),!anyDuplicated(paste(m$Pot_ID,m$Time)))
  rownames(m)<-m$SampleID
  m$Group <- factor(m$Group,levels=G); m$Treatment<-factor(m$Treatment,levels=c("NOI","MIX")); m$Regime<-factor(m$Regime,levels=c("Pre-stress","WW","WS"))
  counts<-as.matrix(ctab[,m$SampleID,drop=FALSE]); rownames(counts)<-ctab$ASV_ID
  stopifnot(is.numeric(counts),!anyNA(counts),all(is.finite(counts)),all(counts>=0),all(counts==floor(counts)),all(colSums(counts)>0),all(rowSums(counts)>0))
  storage.mode(counts)<-"integer"
  tax<-tax[match(rownames(counts),tax$ASV_ID),,drop=FALSE]; rownames(tax)<-tax$ASV_ID
  original <- file.path("Source",paste0(sp,"_BMR_taxonomy_table.tsv"))
  if(file.exists(original)) {
    oo<-read_tsv(original); stopifnot(setequal(oo[[1]],rownames(counts)),all(m$BMR_ID %in% names(oo)))
    oo<-oo[match(rownames(counts),oo[[1]]),,drop=FALSE]
    stopifnot(all(as.matrix(oo[,m$BMR_ID,drop=FALSE])==counts),all(oo$Taxonomy==tax$Original_lineage),all(oo$Sequence==tax$Sequence))
  }
  organelle <- apply(tax[,RANKS,drop=FALSE],1,function(x) any(grepl("chloroplast|mitochondria",x,ignore.case=TRUE)))
  keep <- tax$Kingdom=="Bacteria" & !organelle
  bacterial<-counts[keep,,drop=FALSE]; bacterial<-bacterial[rowSums(bacterial)>0,,drop=FALSE]
  clean_tax<-tax[rownames(bacterial),,drop=FALSE]
  d<-ds[match(m$SampleID,ds$SampleID),,drop=FALSE]; stopifnot(all(m$BMR_ID==d$BMR_ID),all(colSums(counts)<=d[["non-chimeric"]]))
  q<-cbind(m,d[,setdiff(names(d),c("SampleID","BMR_ID")),drop=FALSE])
  q$Delivered_counts<-colSums(counts); q$Bacterial_counts<-colSums(bacterial)
  q$Observed_ASVs_delivered<-colSums(counts>0); q$Observed_ASVs_bacterial<-colSums(bacterial>0)
  q$Delivered_retention_percent<-100*q$Delivered_counts/q$input
  q$Bacterial_retention_percent<-100*q$Bacterial_counts/q$input
  q$Singletons_delivered<-colSums(counts==1); q$Singletons_bacterial<-colSums(bacterial==1)
  q$Goods_coverage_filtered<-1-q$Singletons_bacterial/q$Bacterial_counts
  write_out(q,"00_Quality_control",paste0(sp,"_sample_QC"))
  write_out(m_all,"00_Quality_control",paste0(sp,"_sample_manifest"))
  write_out(data.frame(ASV_ID=tax$ASV_ID,Kingdom=tax$Kingdom,Organelle=organelle,Included=keep,Reason=ifelse(keep,"Retained",ifelse(organelle,"Organelle","Non-bacterial or unassigned"))),"00_Quality_control",paste0(sp,"_ASV_filter_audit"))
  write_out(data.frame(Species=sp,Delivered_ASVs=nrow(counts),Bacterial_ASVs=nrow(bacterial),Delivered_counts=sum(counts),Bacterial_counts=sum(bacterial),Min_bacterial_depth=min(colSums(bacterial)),Max_bacterial_depth=max(colSums(bacterial))),"00_Quality_control",paste0(sp,"_dataset_summary"))
  stopifnot(nrow(bacterial)==(if(sp=="tomato") 4982L else 5614L),ncol(bacterial)==(if(sp=="tomato") 17L else 18L))
  write_out(data.frame(ASV_ID=rownames(bacterial),bacterial,check.names=FALSE),"00_Quality_control",paste0(sp,"_bacterial_ASV_counts"))
  write_out(clean_tax,"00_Quality_control",paste0(sp,"_bacterial_taxonomy"))
  list(sp=sp,c=bacterial,tax=clean_tax,m=m,q=q,depth=min(colSums(bacterial)))
}

# Taxonomic aggregation
resolved <- function(tax,rank) {
  v<-tax[[rank]]; j<-match(rank,RANKS)
  bad<-is.na(v)|!nzchar(v)|grepl("^(uncultured|unknown|unassigned|unclassified|unidentified|metagenome|not assigned|not_assigned|na$)|incertae[ _]sedis",v,ignore.case=TRUE)
  if(j>2) for(upper in RANKS[2:(j-1)]) bad<-bad | (nzchar(v)&v==tax[[upper]])
  !bad
}
rank_table <- function(obj,rank) {
  tax<-obj$tax; ok<-resolved(tax,rank)
  j<-match(rank,RANKS)
  lin<-apply(tax[,RANKS[seq_len(j)],drop=FALSE],1,paste,collapse=";")
  k<-lin[ok]; counts<-rowsum(obj$c[ok,,drop=FALSE],k,reorder=TRUE)
  idx<-match(rownames(counts),lin)
  info<-data.frame(Taxon_ID=rownames(counts),Taxon=tax[[rank]][idx],Lineage=lin[idx],stringsAsFactors=FALSE)
  list(counts=counts,info=info,ok=ok)
}
composition <- function(obj,rank) {
  labels<-obj$tax[[rank]]; labels[!resolved(obj$tax,rank)]<-"Unclassified"
  counts<-rowsum(obj$c,labels,reorder=TRUE)
  rel<-sweep(counts,2,colSums(obj$c),"/")
  list(counts=counts,rel=rel)
}
rank_long <- function(mat,m) {
  data.frame(Taxon=rep(rownames(mat),ncol(mat)),SampleID=rep(colnames(mat),each=nrow(mat)),Relative_abundance=as.vector(mat),Group=rep(m[colnames(mat),"Group"],each=nrow(mat)),stringsAsFactors=FALSE)
}
shared_tax_palette <- function(objs,rank,n) {
  tabs<-lapply(objs,function(o) rowMeans(composition(o,rank)$rel)); alln<-sort(unique(unlist(lapply(tabs,names))))
  alln<-setdiff(alln,c("Unclassified","Other")); means<-sapply(tabs,function(v){x<-setNames(rep(0,length(alln)),alln); x[intersect(names(v),alln)]<-v[intersect(names(v),alln)]; x})
  nm<-head(names(sort(rowMeans(means),decreasing=TRUE)),n)
  colors<-setNames(c("#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E","#E6AB02","#A6761D","#1F78B4","#B2DF8A","#FB9A99","#CAB2D6","#6A3D9A")[seq_along(nm)],nm)
  c(colors,Unclassified="#E7E7E7",Other="#CCCCCC")
}
collapse_composition <- function(obj,rank,palette) {
  rel<-composition(obj,rank)$rel; labels<-ifelse(rownames(rel) %in% names(palette),rownames(rel),"Other")
  r<-rowsum(rel,labels,reorder=FALSE)
  out<-matrix(0,nrow=length(palette),ncol=ncol(r),dimnames=list(names(palette),colnames(r)))
  out[rownames(r),]<-r; stopifnot(all(abs(colSums(out)-1)<1e-8)); out
}
base_theme <- theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),strip.background=element_rect(fill="grey94",colour="grey70"),strip.text=element_text(face="bold"),plot.title=element_text(face="bold",size=11),axis.title=element_text(size=10),legend.title=element_text(face="bold"))
save_plot <- function(p,folder,name,width,height,tiff=FALSE) {
  path<-file.path(OUT,folder,name)
  ggsave(paste0(path,".pdf"),p,width=width,height=height,units="in",limitsize=FALSE,bg="white")
  ggsave(paste0(path,".png"),p,width=width,height=height,units="in",dpi=300,limitsize=FALSE,bg="white")
  if(tiff&&EXPORT_TIFF) ggsave(paste0(path,".tiff"),p,width=width,height=height,units="in",dpi=300,compression="lzw",limitsize=FALSE,bg="white")
}
plot_composition <- function(obj,rank,palette,groups=G,legend=TRUE) {
  mat<-collapse_composition(obj,rank,palette); z<-rank_long(mat,obj$m); z<-z[z$Group %in% groups,,drop=FALSE]
  z$Group<-factor(as.character(z$Group),levels=groups,labels=pretty_group(groups)); z$Taxon<-factor(z$Taxon,levels=names(palette)); z$SampleID<-factor(z$SampleID,levels=obj$m$SampleID)
  p<-ggplot(z,aes(SampleID,Relative_abundance,fill=Taxon))+geom_col(width=.85,position=position_stack(reverse=TRUE))+facet_grid(~Group,scales="free_x",space="free_x")+
    scale_fill_manual(values=palette,limits=names(palette),drop=FALSE)+scale_y_continuous(limits=c(0,1.0000001),breaks=seq(0,1,.25),expand=expansion(mult=c(0,.01)))+
    labs(x=NULL,y="Relative abundance",fill=rank)+base_theme+theme(axis.text.x=element_text(size=8),legend.position=if(legend) "bottom" else "none")+guides(fill=guide_legend(ncol=3,byrow=TRUE))
  p
}

# Rarefaction and alpha diversity
rarefaction_qc <- function(obj) {
  vals<-lapply(colnames(obj$c),function(s){
    x<-obj$c[,s]; n<-sum(x); dd<-sort(unique(c(0L,as.integer(round(seq(1,n,length.out=50))),as.integer(round(exp(seq(log(1),log(n),length.out=40)))),obj$depth,n))); dd<-dd[dd<=n]
    rr<-vapply(dd,function(d) if(d==0) 0 else as.numeric(suppressWarnings(vegan::rarefy(matrix(x,nrow=1),sample=d))),numeric(1))
    data.frame(SampleID=s,Group=obj$m[s,"Group"],Depth=dd,Expected_ASVs=rr)
  }); z<-do.call(rbind,vals)
  write_out(z,"00_Quality_control",paste0(obj$sp,"_rarefaction_curves"))
  p<-ggplot(z,aes(Depth,Expected_ASVs,group=SampleID,colour=Group))+geom_line(linewidth=.7)+geom_vline(xintercept=obj$depth,linetype=2)+scale_colour_manual(values=GROUP_COL,labels=pretty_group,drop=FALSE)+labs(x="Retained bacterial counts",y="Expected observed ASVs",colour=NULL,title=paste(tools::toTitleCase(obj$sp),"rarefaction (delivered, filtered ASVs)"))+base_theme+theme(legend.position="bottom")
  save_plot(p,"00_Quality_control",paste0(obj$sp,"_rarefaction"),8,5)
  if(obj$sp=="tomato") save_plot(p+coord_cartesian(xlim=c(0,6000)),"00_Quality_control","tomato_rarefaction_zoom_S2",8,5)
}
alpha_and_rare_bray <- function(obj,depth=obj$depth,seed=SEED) {
  stopifnot(depth<=min(colSums(obj$c)),depth>0)
  x<-t(obj$c); set.seed(seed)
  expected<-as.numeric(suppressWarnings(vegan::rarefy(x,sample=depth)))
  sh<-matrix(NA_real_,nrow=nrow(x),ncol=N_RARE)
  dm<-matrix(0,nrow=nrow(x),ncol=nrow(x),dimnames=list(rownames(x),rownames(x)))
  for(i in seq_len(N_RARE)) {
    r<-suppressWarnings(vegan::rrarefy(x,sample=depth))
    sh[,i]<-vegan::diversity(r,index="shannon")
    dm<-dm+as.matrix(vegan::vegdist(r,method="bray"))/N_RARE
  }
  a<-data.frame(SampleID=rownames(x),Group=obj$m[rownames(x),"Group"],Depth=depth,Reads=rowSums(x),Observed_ASVs_raw=rowSums(x>0),Shannon_raw=vegan::diversity(x,index="shannon"),Observed_ASVs=expected,Shannon=rowMeans(sh),Shannon_MC_SD=apply(sh,1,sd),stringsAsFactors=FALSE)
  list(alpha=a,rare_bray=as.dist(dm))
}
alpha_summary <- function(a) {
  out<-lapply(c("Observed_ASVs","Shannon","Observed_ASVs_raw","Shannon_raw"),function(metric) do.call(rbind,lapply(split(a,a$Group,drop=TRUE),function(x) data.frame(Group=as.character(x$Group[1]),Metric=metric,n=nrow(x),Mean=mean(x[[metric]]),SE=se(x[[metric]]),Depth=x$Depth[1]))))
  do.call(rbind,out)
}

# Permutation tests
perms <- function(n,seed) {
  set.seed(seed)
  if(n<=6L) {
    enum<-function(x) {if(length(x)==1L) return(matrix(x,nrow=1)); do.call(rbind,lapply(seq_along(x),function(i) cbind(x[i],enum(x[-i]))))}
    pm<-enum(seq_len(n)); pm<-pm[!apply(pm,1,function(x) all(x==seq_len(n))),,drop=FALSE]
    stopifnot(nrow(pm)==factorial(n)-1); return(pm)
  }
  how<-permute::how(nperm=N_PERM)
  pm<-as.matrix(permute::shuffleSet(n,nset=N_PERM,control=how))
  pm<-pm[!apply(pm,1,function(x) all(x==seq_len(n))),,drop=FALSE]
  unique(pm)
}
subset_dist <- function(d,ids) as.dist(as.matrix(d)[ids,ids,drop=FALSE])
model_rows <- function(tab,terms,model,scope,pm,n) {
  stopifnot(all(terms %in% rownames(tab)))
  z<-as.data.frame(tab[terms,,drop=FALSE]); names(z)<-sub("Pr\\(>F\\)","P_raw",names(z)); names(z)<-sub("^F$","Pseudo_F",names(z)); names(z)<-sub("^SumOfSqs$","SS",names(z))
  if(!"P_raw" %in% names(z)) stop("PERMANOVA p-value column missing")
  data.frame(Scope=scope,Model=model,Term=terms,n=n,Permutations=nrow(pm),Permutation_scheme=if(n<=6) "Exact unrestricted sample indices" else "Random unrestricted sample indices",Residual_df=tab["Residual","Df"],Residual_SS=tab["Residual","SumOfSqs"],Total_df=tab["Total","Df"],Total_SS=tab["Total","SumOfSqs"],z,row.names=NULL,check.names=FALSE)
}
model_test <- function(d,m,seed=SEED) {
  i0<-m$Time=="T0"; it<-m$Time=="Tf"; m0<-droplevels(m[i0,,drop=FALSE]); mt<-droplevels(m[it,,drop=FALSE]); d0<-subset_dist(d,m0$SampleID); dt<-subset_dist(d,mt$SampleID)
  p0<-perms(nrow(m0),seed); pt<-perms(nrow(mt),seed+1L)
  a0<-vegan::adonis2(d0~Treatment,data=m0,permutations=p0,by=NULL)
  at<-vegan::adonis2(dt~Treatment*Regime,data=mt,permutations=pt,by=NULL)
  ai<-vegan::adonis2(dt~Treatment*Regime,data=mt,permutations=pt,by="margin")
  am<-vegan::adonis2(dt~Treatment+Regime,data=mt,permutations=pt,by="margin")
  rbind(model_rows(a0,"Model","Treatment","T0",p0,nrow(m0)),model_rows(at,"Model","Treatment * Regime","Tf",pt,nrow(mt)),model_rows(ai,"Treatment:Regime","Treatment * Regime","Tf interaction",pt,nrow(mt)),model_rows(am,c("Treatment","Regime"),"Treatment + Regime","Tf additive",pt,nrow(mt)))
}
pair_test <- function(d,m,seed=SEED) {
  out<-lapply(seq_len(nrow(CONTRASTS))[-1],function(i){
    g<-CONTRASTS[i,]; mm<-droplevels(m[m$Group %in% c(g$A,g$B),,drop=FALSE]); dd<-subset_dist(d,mm$SampleID); pp<-perms(nrow(mm),seed+i)
    t<-vegan::adonis2(dd~Group,data=mm,permutations=pp,by=NULL)
    z<-model_rows(t,"Model","Group",g$Contrast,pp,nrow(mm)); z$Group_A<-g$A; z$Group_B<-g$B; z$n_A<-sum(mm$Group==g$A); z$n_B<-sum(mm$Group==g$B); z
  }); do.call(rbind,out)
}
dispersion_one <- function(d,m,group,scope,seed) {
  grp<-droplevels(factor(group)); stopifnot(all(table(grp)>=2))
  pp<-perms(nrow(m),seed)
  bd<-vegan::betadisper(d,grp,type="median",bias.adjust=TRUE,add="lingoes")
  test<-vegan::permutest(bd,permutations=pp,pairwise=FALSE)
  tab<-as.data.frame(test$tab); pcol<-grep("Pr\\(>F\\)",names(tab),value=TRUE)
  stopifnot(length(pcol)==1)
  a<-data.frame(Scope=scope,n=nrow(m),Permutations=nrow(pp),DF_group=tab$Df[1],DF_residual=tab$Df[2],F=tab$F[1],P_raw=tab[[pcol]][1])
  b<-data.frame(Scope=scope,SampleID=m$SampleID,Group=as.character(grp),Distance_to_median=as.numeric(bd$distances))
  list(test=a,distances=b)
}
dispersion_tests <- function(d,m,seed=SEED) {
  m0<-droplevels(m[m$Time=="T0",,drop=FALSE]); mt<-droplevels(m[m$Time=="Tf",,drop=FALSE])
  a<-list(dispersion_one(subset_dist(d,m0$SampleID),m0,m0$Treatment,"T0",seed),dispersion_one(subset_dist(d,mt$SampleID),mt,mt$Group,"Tf four groups",seed+1L))
  for(i in seq_len(nrow(CONTRASTS))[-1]) {
    g<-CONTRASTS[i,]; mm<-droplevels(m[m$Group %in% c(g$A,g$B),,drop=FALSE]); a[[length(a)+1L]]<-dispersion_one(subset_dist(d,mm$SampleID),mm,mm$Group,g$Contrast,seed+i)
  }
  t<-do.call(rbind,lapply(a,`[[`,"test")); t$P_Holm<-p.adjust(t$P_raw,"holm")
  list(test=t,distances=do.call(rbind,lapply(a,`[[`,"distances")))
}
alpha_tests <- function(a,m,seed=SEED) {
  out<-lapply(c("Observed_ASVs","Shannon"),function(metric){
    v<-setNames(a[[metric]],a$SampleID); dd<-dist(matrix(v[m$SampleID],ncol=1,dimnames=list(m$SampleID,metric))); mo<-model_test(dd,m,seed); mo$Metric<-metric
    pa<-pair_test(dd,m,seed); pa$Metric<-metric
    pa$Mean_A<-vapply(pa$Group_A,function(g) mean(v[as.character(m$Group)==g]),numeric(1)); pa$Mean_B<-vapply(pa$Group_B,function(g) mean(v[as.character(m$Group)==g]),numeric(1)); pa$Difference_B_minus_A<-pa$Mean_B-pa$Mean_A
    list(model=mo,pair=pa)
  }); model<-do.call(rbind,lapply(out,`[[`,"model")); pair<-do.call(rbind,lapply(out,`[[`,"pair")); model$P_Holm<-p.adjust(model$P_raw,"holm"); pair$P_Holm<-p.adjust(pair$P_raw,"holm")
  model$Mean_NOI<-NA_real_; model$Mean_MIX<-NA_real_; model$Difference_MIX_minus_NOI<-NA_real_
  for(i in which(model$Scope=="T0")){v<-setNames(a[[model$Metric[i]]],a$SampleID);model$Mean_NOI[i]<-mean(v[m$Group=="T0_NOI"]);model$Mean_MIX[i]<-mean(v[m$Group=="T0_MIX"]);model$Difference_MIX_minus_NOI[i]<-model$Mean_MIX[i]-model$Mean_NOI[i]}
  list(model=model,pair=pair)
}
beta_tests <- function(d,m,seed=SEED) {
  a<-model_test(d,m,seed); a$P_Holm<-p.adjust(a$P_raw,"holm")
  p<-pair_test(d,m,seed); p$P_Holm<-p.adjust(p$P_raw,"holm")
  ds<-dispersion_tests(d,m,seed); list(model=a,pair=p,dispersion=ds$test,distances=ds$distances)
}

# Ordination
pcoa_one <- function(d,m,groups,panel) {
  mm<-droplevels(m[m$Group %in% groups,,drop=FALSE]); dd<-subset_dist(d,mm$SampleID)
  raw<-vegan::wcmdscale(dd,eig=TRUE); pc<-vegan::wcmdscale(dd,eig=TRUE,add="lingoes")
  eig<-pc$eig; pos<-eig[eig>0]; prop<-100*pos/sum(pos)
  pts<-as.matrix(pc$points); stopifnot(ncol(pts)>=2)
  z<-data.frame(Panel=panel,SampleID=rownames(pts),Group=mm[rownames(pts),"Group"],PCoA1=pts[,1],PCoA2=pts[,2],Axis1_percent=prop[1],Axis2_percent=prop[2],Lingoes_constant=if(is.null(pc$ac)) 0 else pc$ac,Negative_eigen_fraction_raw=sum(abs(raw$eig[raw$eig<0]))/sum(abs(raw$eig)),row.names=NULL)
  p<-ggplot(z,aes(PCoA1,PCoA2,fill=Group))+geom_point(shape=21,size=3.4,colour="grey20",stroke=.45)+geom_text(aes(label=SampleID),nudge_y=.008,size=2.7,check_overlap=TRUE)+scale_fill_manual(values=GROUP_COL,labels=unname(GROUP_LABEL[groups]),breaks=groups,drop=FALSE)+coord_equal()+labs(x=sprintf("PCoA 1 (%.1f%%)",prop[1]),y=sprintf("PCoA 2 (%.1f%%)",prop[2]),fill=NULL,title=paste0(panel,") ",PANEL_NAMES[panel]))+base_theme+theme(legend.position="bottom")+guides(fill=guide_legend(nrow=2,byrow=TRUE))
  list(plot=p,scores=z,eigen=data.frame(Panel=panel,Axis=seq_along(eig),Eigenvalue=eig))
}

# Differential abundance (ALDEx2)
da_one <- function(obj,rank,i,seed) {
  co<-CONTRASTS[i,]; rt<-rank_table(obj,rank); m<-obj$m
  ida<-m$SampleID[m$Group==co$A]; idb<-m$SampleID[m$Group==co$B]; ids<-c(ida,idb)
  cc<-rt$counts[,ids,drop=FALSE]; ra<-sweep(cc,2,colSums(obj$c[,ids,drop=FALSE]),"/")
  eligible<-rowSums(cc>0)>=MIN_PREVALENCE & rowSums(cc)>=MIN_TOTAL
  z<-cbind(data.frame(Species=obj$sp,Rank=rank,Contrast=co$Contrast,Group_A=co$A,Group_B=co$B,n_A=length(ida),n_B=length(idb),stringsAsFactors=FALSE),rt$info)
  z$Prevalence_A<-rowSums(cc[,ida,drop=FALSE]>0); z$Prevalence_B<-rowSums(cc[,idb,drop=FALSE]>0)
  z$Total_counts<-rowSums(cc); z$Mean_relative_A<-rowMeans(ra[,ida,drop=FALSE]); z$Mean_relative_B<-rowMeans(ra[,idb,drop=FALSE]); z$Relative_difference_B_minus_A<-z$Mean_relative_B-z$Mean_relative_A
  z$Tested<-eligible; z$Filter_reason<-ifelse(eligible,"",ifelse(rowSums(cc>0)<MIN_PREVALENCE,"Prevalence < 2 samples","Total count < 10"));
  if(sum(eligible)<2) { z$Tested<-FALSE; z$Filter_reason<-"Fewer than two eligible taxa for CLR"; return(z) }
  input<-cc[eligible,,drop=FALSE]; cond<-c(rep("A",length(ida)),rep("B",length(idb)))
  set.seed(seed+i+(if(rank=="Genus") 1000L else 0L))
  clr<-ALDEx2::aldex.clr(input,cond,mc.samples=MC_SAMPLES,denom="all",verbose=FALSE)
  tt<-as.data.frame(ALDEx2::aldex.ttest(clr,paired.test=FALSE,verbose=FALSE))
  ef<-as.data.frame(ALDEx2::aldex.effect(clr,CI=TRUE,verbose=FALSE))
  stopifnot(all(c("we.ep","we.eBH") %in% names(tt)),all(c("effect","diff.btw") %in% names(ef)),setequal(rownames(tt),rownames(input)),setequal(rownames(ef),rownames(input)))
  out<-cbind(tt,ef[rownames(tt),setdiff(names(ef),names(tt)),drop=FALSE])
  for(nm in names(out)) z[[nm]]<-out[match(z$Taxon_ID,rownames(out)),nm]
  logc<-log2(input+.5); clr_check<-sweep(logc,2,colMeans(logc),"-")
  delta<-apply(clr_check[,idb,drop=FALSE],1,median)-apply(clr_check[,ida,drop=FALSE],1,median)
  z$Median_CLR_B_minus_A_pseudocount_check<-delta[match(z$Taxon_ID,names(delta))]
  z
}

# BH screening across contrasts and ranks
da_all <- function(obj,seed=SEED) {
  z<-fill_bind(lapply(c("Family","Genus"),function(rank) fill_bind(lapply(seq_len(nrow(CONTRASTS)),function(i) da_one(obj,rank,i,seed)))))
  if(!"we.ep" %in% names(z)) z$we.ep<-NA_real_
  if(!"we.eBH" %in% names(z)) z$we.eBH<-NA_real_
  z$BH_pooled_expected_Welch<-NA_real_; eligible<-z$Tested & is.finite(z$we.ep)
  z$BH_pooled_expected_Welch[eligible]<-p.adjust(z$we.ep[eligible],"BH")
  z$Significant_conservative<-eligible & !is.na(z$we.eBH) & z$we.eBH<.05 & !is.na(z$BH_pooled_expected_Welch) & z$BH_pooled_expected_Welch<.05
  z$Test_status<-ifelse(!z$Tested,"Not tested: filter",ifelse(is.finite(z$we.ep)&is.finite(z$we.eBH),"Tested","Tested but p unavailable"))
  z
}

# Target taxa (descriptive)
target_taxa <- function(obj) {
  defs<-list(Yersiniaceae=c("Family","Yersiniaceae"),Pseudomonadaceae=c("Family","Pseudomonadaceae"),Serratia=c("Genus","Serratia"),Pseudomonas=c("Genus","Pseudomonas"))
  zz<-list(); aa<-list()
  for(nm in names(defs)) {
    v<-defs[[nm]]; ix<-obj$tax[[v[1]]]==v[2]; ct<-colSums(obj$c[ix,,drop=FALSE]); total<-colSums(obj$c)
    zz[[nm]]<-data.frame(Taxon=nm,Rank=v[1],SampleID=names(ct),Group=obj$m[names(ct),"Group"],Counts=ct,Total_bacterial_counts=total,Relative_abundance=ct/total,Detected=ct>0,ASVs_detected=colSums(obj$c[ix,,drop=FALSE]>0))
    if(any(ix)) aa[[nm]]<-data.frame(Target=nm,obj$tax[ix,c("ASV_ID",RANKS,"Confidence","Sequence"),drop=FALSE],obj$c[ix,,drop=FALSE],check.names=FALSE,row.names=NULL)
  }
  a<-do.call(rbind,zz); s<-do.call(rbind,lapply(split(a,list(a$Taxon,a$Group),drop=TRUE),function(x) data.frame(Taxon=x$Taxon[1],Group=as.character(x$Group[1]),n=nrow(x),Detected_n=sum(x$Detected),Mean_relative=mean(x$Relative_abundance),SE_relative=se(x$Relative_abundance))))
  list(samples=a,summary=s,asvs=fill_bind(aa))
}
write_stats <- function(stats,folder,prefix) for(nm in names(stats)) write_out(stats[[nm]],folder,paste0(prefix,"_",nm))
run_scenario <- function(obj,tag,depth=obj$depth,main=FALSE,precomputed=NULL) {
  message("Analysing ",obj$sp," / ",tag," (",ncol(obj$c)," samples; depth ",depth,")")
  sp<-obj$sp; pref<-paste(sp,tag,sep="_"); seed<-SEED+(if(sp=="hemp") 10000L else 0L)
  a<-if(is.null(precomputed)) alpha_and_rare_bray(obj,depth,seed) else precomputed; d<-vegan::vegdist(t(sweep(obj$c,2,colSums(obj$c),"/")),method="bray")
  al<-alpha_tests(a$alpha,obj$m,seed); be<-beta_tests(d,obj$m,seed); br<-beta_tests(a$rare_bray,obj$m,seed)
  folder_a<-if(main) "02_Alpha_diversity" else "09_Sensitivity"; folder_b<-if(main) "04_PERMANOVA_PERMDISP" else "09_Sensitivity"
  write_out(a$alpha,folder_a,paste0(pref,"_alpha_samples")); write_out(alpha_summary(a$alpha),folder_a,paste0(pref,"_alpha_summary")); write_stats(al,folder_a,paste0(pref,"_alpha")); write_stats(be,folder_b,paste0(pref,"_Bray")); write_stats(br,"09_Sensitivity",paste0(pref,"_rarefied_Bray"))
  if(main) {
    write.csv(as.matrix(d),file.path(OUT,"03_Beta_diversity",paste0(sp,"_Bray_matrix.csv")))
    write.csv(as.matrix(a$rare_bray),file.path(OUT,"09_Sensitivity",paste0(sp,"_mean_rarefied_Bray_matrix.csv")))
  }
  list(alpha=a$alpha,d=d,rare_bray=a$rare_bray,alpha_stats=al,beta_stats=be,rare_beta_stats=br)
}

# Primary analysis
objs<-list(tomato=qc_load("tomato"),hemp=qc_load("hemp"))
FAM_COL<-shared_tax_palette(objs,"Family",TOP_FAMILY); GEN_COL<-shared_tax_palette(objs,"Genus",TOP_GENUS)
write_out(fill_bind(list(data.frame(Rank="Group",Taxon=names(GROUP_COL),Colour=unname(GROUP_COL)),data.frame(Rank="Phylum",Taxon=names(PHY_COL),Colour=unname(PHY_COL)),data.frame(Rank="Family",Taxon=names(FAM_COL),Colour=unname(FAM_COL)),data.frame(Rank="Genus",Taxon=names(GEN_COL),Colour=unname(GEN_COL)))),"00_Quality_control","shared_palettes")
all_da<-list(); all_al<-list(); all_be<-list(); all_target<-list(); primary<-list()
for(sp in names(objs)) {
  obj<-objs[[sp]]; rarefaction_qc(obj); z<-run_scenario(obj,"primary",main=TRUE)
  primary[[sp]]<-z; all_al[[sp]]<-z$alpha_stats; all_be[[sp]]<-z$beta_stats
  for(rank in c("Phylum","Family","Genus")) {
    tt<-composition(obj,rank); write_out(rank_long(tt$rel,obj$m),"01_Taxonomic_composition",paste0(sp,"_",rank,"_relative_all_taxa"))
    pal<-switch(rank,Phylum=PHY_COL,Family=FAM_COL,Genus=GEN_COL)
    p<-plot_composition(obj,rank,pal)+ggtitle(paste(tools::toTitleCase(sp),rank,"composition")); save_plot(p,"01_Taxonomic_composition",paste0(sp,"_",rank,"_composition"),12,5)
  }
  pp<-lapply(names(PANEL_GROUPS),function(panel) pcoa_one(z$d,obj$m,PANEL_GROUPS[[panel]],panel))
  write_out(do.call(rbind,lapply(pp,`[[`,"scores")),"03_Beta_diversity",paste0(sp,"_PCoA_scores")); write_out(do.call(rbind,lapply(pp,`[[`,"eigen")),"03_Beta_diversity",paste0(sp,"_PCoA_eigenvalues"))
  seed<-SEED+(if(sp=="hemp") 10000L else 0L)
  da<-da_all(obj,seed); all_da[[sp]]<-da; write_out(da,"05_Differential_abundance",paste0(sp,"_ALDEx2_all_taxa_all_contrasts")); write_out(da[da$Significant_conservative,,drop=FALSE],"05_Differential_abundance",paste0(sp,"_ALDEx2_conservative_significant"))
  dt<-target_taxa(obj); all_target[[sp]]<-dt; write_stats(dt,"06_Targeted_taxa",sp)
  p<-ggplot(dt$samples,aes(Group,100*Relative_abundance,fill=Group))+geom_point(shape=21,colour="black",size=2.8,position=position_jitter(width=.09,height=0,seed=SEED))+facet_wrap(~Taxon,scales="free_y",ncol=2)+scale_fill_manual(values=GROUP_COL)+scale_x_discrete(labels=pretty_group)+labs(x=NULL,y="Relative abundance (%)",title=paste(tools::toTitleCase(sp),"targeted taxa (descriptive)"))+base_theme+theme(axis.text.x=element_text(angle=40,hjust=1),legend.position="none")
  save_plot(p,"06_Targeted_taxa",paste0(sp,"_target_taxa"),9,7)
}

# Sensitivity to S2
sens<-objs$tomato; sens$m<-sens$m[sens$m$SampleID!="S2",,drop=FALSE]; sens$c<-sens$c[,sens$m$SampleID,drop=FALSE]; sens$c<-sens$c[rowSums(sens$c)>0,,drop=FALSE]; sens$tax<-sens$tax[rownames(sens$c),,drop=FALSE]
fixed_input<-list(alpha=primary$tomato$alpha[match(sens$m$SampleID,primary$tomato$alpha$SampleID),,drop=FALSE],rare_bray=subset_dist(primary$tomato$rare_bray,sens$m$SampleID))
fixed<-run_scenario(sens,"no_S2_fixed_depth",depth=objs$tomato$depth,precomputed=fixed_input)
newdepth<-min(colSums(sens$c)); red<-run_scenario(sens,"no_S2_redepth",depth=newdepth)
write_out(da_all(sens,SEED),"09_Sensitivity","tomato_no_S2_ALDEx2_all_taxa_all_contrasts")

# Combined outputs
for(nm in c("model","pair")) {
  write_out(fill_bind(lapply(names(all_al),function(sp) data.frame(Species=sp,all_al[[sp]][[nm]],check.names=FALSE))),"08_Supplementary_tables",paste0("Alpha_",nm))
}
for(nm in c("model","pair","dispersion","distances")) {
  write_out(fill_bind(lapply(names(all_be),function(sp) data.frame(Species=sp,all_be[[sp]][[nm]],check.names=FALSE))),"08_Supplementary_tables",paste0("Beta_",nm))
}
for(sp in names(all_da)) for(rank in c("Family","Genus")) {
  write_out(all_da[[sp]][all_da[[sp]]$Rank==rank,,drop=FALSE],"08_Supplementary_tables",paste0(sp,"_",rank,"_full_ALDEx2"))
}
writeLines(capture.output(sessionInfo()),file.path(OUT,"00_Quality_control","sessionInfo.txt"))
writeLines(c(paste("Completed:",Sys.time()),paste("R:",getRversion()),paste("Seed:",SEED),paste("Rarefactions:",N_RARE),paste("ALDEx2 MC:",MC_SAMPLES),paste("Tomato depth:",objs$tomato$depth),paste("Hemp depth:",objs$hemp$depth),paste("Tomato no-S2 revised depth:",newdepth)),file.path(OUT,"RUN_STATUS.txt"))
message("Complete. See Output/RUN_STATUS.txt and Output/00_Quality_control/sessionInfo.txt.")

# Figures and supplementary tables
source("Manuscript_export.R")
