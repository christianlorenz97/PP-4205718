local({
  suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
  O <- 'Output'; M <- 'Manuscript_ready'; F <- file.path(M,'Figures'); T <- file.path(M,'Tables')
  if(!file.exists(file.path(O,'RUN_STATUS.txt')) || !any(grepl('^Completed:',readLines(file.path(O,'RUN_STATUS.txt'))))) stop('A completed analytical Output is required.')
  dir.create(F,recursive=TRUE,showWarnings=FALSE); dir.create(T,recursive=TRUE,showWarnings=FALSE)
  writeLines('INCOMPLETE',file.path(M,'EXPORT_STATUS.txt'))
  Q <- file.path(O,'00_Quality_control'); A <- file.path(O,'08_Supplementary_tables','Extended_exports'); dir.create(A,recursive=TRUE,showWarnings=FALSE)
  save_extended <- function(x,nm) write.csv(x,file.path(A,paste0(nm,'.csv')),row.names=FALSE,na='')
  rd <- function(folder,name) read.csv(file.path(O,folder,paste0(name,'.csv')),check.names=FALSE,stringsAsFactors=FALSE,na.strings=c('','NA'))
  save_csv <- function(x,nm) write.csv(x,file.path(T,paste0(nm,'.csv')),row.names=FALSE,na='')
  spp <- c('tomato','hemp'); cap <- function(s) tools::toTitleCase(s)
  bindsp <- function(fun) do.call(rbind,lapply(spp,function(s) {z<-fun(s); if(!'Species'%in%names(z)) z<-data.frame(Species=cap(s),z,check.names=FALSE); z}))
  pal <- rd('00_Quality_control','shared_palettes'); palette <- function(rank) {p<-pal[pal$Rank==rank,];setNames(p$Colour,p$Taxon)}
  cols<-palette('Group'); G<-names(cols); labs_g<-setNames(c('T0 NOI','T0 MIX','Tf WW-NOI','Tf WW-MIX','Tf WS-NOI','Tf WS-MIX'),G)
  theme_p<-theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),plot.title=element_text(face='bold',size=11),axis.title=element_text(size=10),legend.title=element_text(face='bold'),legend.position='bottom',plot.tag=element_text(face='bold'))
  savefig<-function(p,nm,w,h,folder=F) {for(ext in c('pdf','png','tiff')) {args<-list(filename=file.path(folder,paste0(nm,'.',ext)),plot=p,width=w,height=h,units='in',dpi=300,bg='white',limitsize=FALSE); if(ext=='tiff') args$compression<-'lzw'; do.call(ggsave,args)}}

  # Alpha diversity
  alpha_plot<-function(s,metric,tag) {
    a<-rd('02_Alpha_diversity',paste0(s,'_primary_alpha_samples')); a$Group<-factor(a$Group,G); a$Value<-a[[metric]]; a$x<-match(a$Group,G)+ifelse(match(a$Group,G)>2,.65,0)
    u<-do.call(rbind,lapply(split(a,a$Group,drop=TRUE),function(x) data.frame(Group=x$Group[1],x=x$x[1],Mean=mean(x$Value),SE=sd(x$Value)/sqrt(nrow(x)))))
    xx<-seq_along(G)+ifelse(seq_along(G)>2,.65,0)
    ggplot(u,aes(x,Mean,fill=Group))+geom_col(width=.72,colour='grey20',linewidth=.3)+geom_errorbar(aes(ymin=pmax(0,Mean-SE),ymax=Mean+SE),width=.17)+geom_vline(xintercept=2.825,linetype=3,colour='grey60')+scale_fill_manual(values=cols,limits=G,drop=FALSE)+scale_x_continuous(breaks=xx,labels=unname(labs_g),expand=expansion(add=.5))+scale_y_continuous(expand=expansion(mult=c(0,.1)))+labs(title=paste0(tag,') ',cap(s),' | ',if(metric=='Observed_ASVs') 'Observed ASVs' else 'Shannon'),x=NULL,y=if(metric=='Observed_ASVs') 'Expected observed ASVs' else 'Shannon index')+theme_p+theme(legend.position='none',axis.text.x=element_text(angle=35,hjust=1,size=8))
  }
  p6<-wrap_plots(alpha_plot('tomato','Observed_ASVs','a'),alpha_plot('hemp','Observed_ASVs','b'),alpha_plot('tomato','Shannon','c'),alpha_plot('hemp','Shannon','d'),ncol=2)
  savefig(p6,'Fig6_Alpha_diversity',10,7)

  # Beta diversity
  pcoa_plot<-function(s,panel,tag) {
    a<-rd('03_Beta_diversity',paste0(s,'_PCoA_scores')); a<-a[a$Panel==panel,]; stopifnot(nrow(a)>0); gs<-if(panel=='a') G[1:2] else G[3:6]; a$Group<-factor(a$Group,gs)
    b<-rd('04_PERMANOVA_PERMDISP',paste0(s,'_primary_Bray_model')); b<-b[b$Scope==(if(panel=='a') 'T0' else 'Tf'),,drop=FALSE]; stopifnot(nrow(b)==1)
    ggplot(a,aes(PCoA1,PCoA2,fill=Group))+geom_hline(yintercept=0,colour='grey80',linetype=3)+geom_vline(xintercept=0,colour='grey80',linetype=3)+geom_point(shape=21,size=3.6,colour='grey20',stroke=.5)+geom_text(aes(label=SampleID),nudge_y=.008,size=2.7,check_overlap=TRUE)+scale_fill_manual(values=cols,breaks=gs,labels=unname(labs_g[gs]),drop=FALSE)+coord_equal()+labs(title=paste0(tag,') ',cap(s),' | ',if(panel=='a') 'T0' else 'Tf'),subtitle=sprintf('Global PERMANOVA: R² = %.3f; Holm P = %.3f',b$R2,b$P_Holm),x=sprintf('PCoA 1 (%.1f%%)',a$Axis1_percent[1]),y=sprintf('PCoA 2 (%.1f%%)',a$Axis2_percent[1]),fill=NULL)+theme_p+theme(plot.subtitle=element_text(size=8))+guides(fill=guide_legend(nrow=1))
  }
  p7<-wrap_plots(pcoa_plot('tomato','a','a'),pcoa_plot('hemp','a','b'),pcoa_plot('tomato','b','c'),pcoa_plot('hemp','b','d'),ncol=2)
  savefig(p7,'Fig7_Beta_diversity',10,8)

  # Taxonomic composition
  comp_plot<-function(s,rank,tag) {
    a<-rd('01_Taxonomic_composition',paste0(s,'_',rank,'_relative_all_taxa')); pc<-palette(rank); a$Taxon[!a$Taxon%in%names(pc)]<-'Other'; a<-aggregate(Relative_abundance~SampleID+Group+Taxon,a,sum)
    stopifnot(all(abs(tapply(a$Relative_abundance,a$SampleID,sum)-1)<1e-7)); a$Taxon<-factor(a$Taxon,levels=names(pc)); a$Group<-factor(a$Group,G,labels=unname(labs_g)); a$SampleID<-factor(a$SampleID,levels=unique(a$SampleID[order(as.integer(sub('^[SC]','',a$SampleID)))]))
    ggplot(a,aes(SampleID,100*Relative_abundance,fill=Taxon))+geom_col(width=.87,position=position_stack(reverse=TRUE))+facet_grid(~Group,scales='free_x',space='free_x')+scale_fill_manual(values=pc,limits=names(pc),drop=FALSE)+scale_y_continuous(breaks=seq(0,100,25),expand=expansion(mult=c(0,.01)))+labs(title=paste0(tag,') ',cap(s),' | ',rank),x=NULL,y='Relative abundance (%)',fill=rank)+theme_p+theme(axis.text.x=element_text(size=8),strip.text=element_text(size=8),panel.spacing=grid::unit(.18,'lines'))+guides(fill=guide_legend(ncol=4,byrow=TRUE))
  }
  ph <- wrap_plots(comp_plot('tomato','Phylum','a'),comp_plot('hemp','Phylum','b'),ncol=2,guides='collect') & theme(legend.position='bottom')
  ge <- wrap_plots(comp_plot('tomato','Genus','c'),comp_plot('hemp','Genus','d'),ncol=2,guides='collect') & theme(legend.position='bottom')
  pS3 <- wrap_plots(ph,ge,ncol=1)
  savefig(pS3,'FigS3_Taxonomic_composition',15.4,9.5)

  # Rarefaction curves
  rare_plot<-function(s,tag,zoom=FALSE) {
    a<-rd('00_Quality_control',paste0(s,'_rarefaction_curves')); a$Group<-factor(a$Group,G); dep<-rd('00_Quality_control',paste0(s,'_dataset_summary'))$Min_bacterial_depth
    p<-ggplot(a,aes(Depth,Expected_ASVs,group=SampleID,colour=Group))+geom_line(linewidth=.65)+geom_vline(xintercept=dep,linetype=2,colour='grey40')+scale_colour_manual(values=cols,breaks=G,labels=unname(labs_g),drop=FALSE)+scale_x_continuous(labels=function(v) format(v,big.mark=',',scientific=FALSE,trim=TRUE),n.breaks=5)+labs(title=paste0(tag,') ',cap(s),if(zoom) ' | low-depth detail' else ''),x='Retained bacterial counts',y='Expected observed ASVs',colour=NULL)+theme_p
    if(zoom) {p<-p+coord_cartesian(xlim=c(0,6000)); end<-a[a$SampleID=='S2',]; end<-end[which.max(end$Depth),]; p<-p+geom_point(data=end,size=2)+geom_text(data=end,aes(label=SampleID),hjust=1.1,vjust=-.5,show.legend=FALSE)}; p
  }
  p5<-wrap_plots(rare_plot('tomato','a'),rare_plot('hemp','b'),rare_plot('tomato','c',TRUE),design='AB\nCC',guides='collect') & theme(legend.position='bottom')
  savefig(p5,'Rarefaction_combined',10,7,folder=Q)

  # Supplementary tables
  qc<-bindsp(function(s) rd('00_Quality_control',paste0(s,'_sample_QC')))
  manifest<-bindsp(function(s) rd('00_Quality_control',paste0(s,'_sample_manifest')))
  fields<-c('Species','SampleID','Time','Treatment','Regime','Pot_ID','Include','Exclusion_reason','input','filtered','denoised','merged','non-chimeric','percentage of input non-chimeric','Delivered_counts','Bacterial_counts','Observed_ASVs_bacterial','Delivered_retention_percent','Bacterial_retention_percent')
  q<-merge(manifest[,intersect(fields,names(manifest)),drop=FALSE],qc[,c('Species','SampleID',setdiff(intersect(fields,names(qc)),names(manifest))),drop=FALSE],by=c('Species','SampleID'),all.x=TRUE,sort=FALSE); q<-q[order(match(tolower(q$Species),spp),as.integer(sub('^[SC]','',q$SampleID))),fields];save_csv(q,'S9_Sequencing_QC')
  al<-bindsp(function(s) rd('02_Alpha_diversity',paste0(s,'_primary_alpha_summary')));save_csv(al[al$Metric%in%c('Observed_ASVs','Shannon'),],'S10a_Alpha_summary')
  save_csv(rd('08_Supplementary_tables','Alpha_model'),'S10b_Alpha_models');save_csv(rd('08_Supplementary_tables','Alpha_pair'),'S10c_Alpha_contrasts')
  save_csv(rd('08_Supplementary_tables','Beta_model'),'S11a_PERMANOVA_models');save_csv(rd('08_Supplementary_tables','Beta_pair'),'S11b_PERMANOVA_contrasts');save_csv(rd('08_Supplementary_tables','Beta_dispersion'),'S11c_PERMDISP')
  da<-bindsp(function(s) rd('05_Differential_abundance',paste0(s,'_ALDEx2_all_taxa_all_contrasts')))
  for(rank in c('Family','Genus')) {a<-da[da$Rank==rank & da$Tested%in%TRUE,]; save_csv(a,if(rank=='Family') 'S12a_Family_ALDEx2_tested' else 'S12b_Genus_ALDEx2_tested')}
  a<-bindsp(function(s) rd('06_Targeted_taxa',paste0(s,'_samples')))
  ts<-bindsp(function(s) rd('06_Targeted_taxa',paste0(s,'_summary')))
  tc<-aggregate(Counts~Species+Rank+Taxon+Group,a,sum);names(tc)[names(tc)=='Counts']<-'Total_counts'
  ts<-merge(ts,tc,by=c('Species','Taxon','Group'),sort=FALSE)
  stopifnot(nrow(ts)==48)
  save_csv(ts[,c('Species','Rank','Taxon','Group','n','Detected_n','Total_counts','Mean_relative','SE_relative')],'S13_Target_taxa_summary')
  save_extended(a,'Target_taxa_samples')

  # Sensitivity summaries
  sens<-list(); add<-function(s,scenario,analysis,file,folder,depth=NA_integer_) {
    a<-rd(folder,file); a$Species<-s; a$Scenario<-scenario; a$Analysis<-analysis; a$Rarefaction_depth<-depth; if(!'Metric'%in%names(a)) a$Metric<-if(analysis=='Alpha') NA_character_ else 'Bray-Curtis'; a[,c('Species','Scenario','Analysis','Rarefaction_depth','Metric','Scope','Model','Term','n','Permutations','Df','Pseudo_F','R2','P_raw','P_Holm')]
  }
  for(s in spp) {
    d<-rd('00_Quality_control',paste0(s,'_dataset_summary'))$Min_bacterial_depth[1]
    sens[[length(sens)+1]]<-add(s,'primary','Alpha',paste0(s,'_primary_alpha_model'),'02_Alpha_diversity',d)
    sens[[length(sens)+1]]<-add(s,'primary','Bray relative',paste0(s,'_primary_Bray_model'),'04_PERMANOVA_PERMDISP')
    sens[[length(sens)+1]]<-add(s,'primary','Bray rarefied',paste0(s,'_primary_rarefied_Bray_model'),'09_Sensitivity',d)
  }
  for(sc in c('no_S2_fixed_depth','no_S2_redepth')) {
    d<-unique(rd('09_Sensitivity',paste0('tomato_',sc,'_alpha_samples'))$Depth); stopifnot(length(d)==1)
    for(an in c('Alpha','Bray relative','Bray rarefied')) {suffix<-switch(an,Alpha='alpha_model','Bray relative'='Bray_model','Bray rarefied'='rarefied_Bray_model');sens[[length(sens)+1]]<-add('tomato',sc,an,paste0('tomato_',sc,'_',suffix),'09_Sensitivity',if(an=='Bray relative') NA_integer_ else d)}
  }
  ss<-do.call(rbind,sens);save_extended(ss,'Diversity_sensitivity')
  d0<-da[da$Species=='tomato',]; d1<-rd('09_Sensitivity','tomato_no_S2_ALDEx2_all_taxa_all_contrasts'); d0$Scenario<-'primary';d1$Scenario<-'no_S2'
  dd<-rbind(d0,d1[,names(d0),drop=FALSE]); gr<-split(dd,list(dd$Scenario,dd$Rank,dd$Contrast),drop=TRUE)
  ds<-do.call(rbind,lapply(gr,function(x) data.frame(Scenario=x$Scenario[1],Rank=x$Rank[1],Contrast=x$Contrast[1],Tested=sum(x$Tested%in%TRUE),P_available=sum(is.finite(x$we.ep)),BH_below_0_05=sum(x$we.eBH<.05,na.rm=TRUE),Conservative_significant=sum(x$Significant_conservative%in%TRUE))))
  save_extended(ds,'DA_sensitivity')
  disp<-list(); add_disp<-function(s,sc,method,folder,name) {a<-rd(folder,name);a$Species<-s;a$Scenario<-sc;a$Distance<-method;a[,c('Species','Scenario','Distance','Scope','n','Permutations','DF_group','DF_residual','F','P_raw','P_Holm')]}
  for(s in spp) {
    disp[[length(disp)+1]]<-add_disp(s,'primary','Bray relative','04_PERMANOVA_PERMDISP',paste0(s,'_primary_Bray_dispersion'))
    disp[[length(disp)+1]]<-add_disp(s,'primary','Bray rarefied','09_Sensitivity',paste0(s,'_primary_rarefied_Bray_dispersion'))
  }
  for(sc in c('no_S2_fixed_depth','no_S2_redepth')) for(method in c('Bray relative','Bray rarefied')) {
    suf<-if(method=='Bray relative') 'Bray_dispersion' else 'rarefied_Bray_dispersion'
    disp[[length(disp)+1]]<-add_disp('tomato',sc,method,'09_Sensitivity',paste0('tomato_',sc,'_',suf))
  }
  ddisp<-do.call(rbind,disp);save_extended(ddisp,'Dispersion_sensitivity')
  al_sens<-lapply(c('primary','no_S2_fixed_depth','no_S2_redepth'),function(sc){a<-rd(if(sc=='primary') '02_Alpha_diversity' else '09_Sensitivity',paste0('tomato_',sc,'_alpha_summary'));a<-a[a$Group%in%G[1:2] & a$Metric%in%c('Observed_ASVs','Shannon'),];a$Scenario<-sc;a})
  aa<-do.call(rbind,al_sens);save_extended(aa,'Tomato_T0_alpha_sensitivity')
  a10<-ss[ss$Species=='tomato' & ss$Analysis=='Alpha' & ss$Scope=='T0',,drop=FALSE]
  for(g in c('NOI','MIX')) {
    suba<-aa[aa$Group==paste0('T0_',g),,drop=FALSE]
    k<-match(paste(a10$Scenario,a10$Metric),paste(suba$Scenario,suba$Metric))
    stopifnot(!anyNA(k),all(a10$Rarefaction_depth==suba$Depth[k]))
    for(v in c('n','Mean','SE')) a10[[paste0(g,'_',v)]]<-suba[[v]][k]
  }
  save_csv(a10,'S10d_Alpha_sensitivity')
  b11<-ss[ss$Analysis!='Alpha',,drop=FALSE]
  scope<-ifelse(b11$Scope=='Tf','Tf four groups',ifelse(b11$Scope=='T0','T0',NA_character_))
  k<-match(paste(b11$Species,b11$Scenario,b11$Analysis,scope),paste(ddisp$Species,ddisp$Scenario,ddisp$Distance,ddisp$Scope))
  b11$PERMDISP_F<-ddisp$F[k];b11$PERMDISP_P_raw<-ddisp$P_raw[k];b11$PERMDISP_P_Holm<-ddisp$P_Holm[k]
  save_csv(b11,'S11d_Beta_sensitivity')

  # Excel export
  if(requireNamespace('writexl',quietly=TRUE)) {
    fs<-sort(list.files(T,pattern='[.]csv$',full.names=TRUE)); sheets<-lapply(fs,function(f) read.csv(f,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c('','NA')))
    names(sheets)<-sub('_.*','',basename(fs)); stopifnot(!anyDuplicated(names(sheets)))
    idx<-data.frame(Sheet=names(sheets),CSV=basename(fs),Rows=vapply(sheets,nrow,integer(1)))
    writexl::write_xlsx(c(list(Index=idx),sheets),file.path(T,'Supplementary_tables_S9-S13.xlsx'))
  } else {
    snapshot<-file.path(T,'Supplementary_tables_S9-S13.xlsx')
    if(file.exists(snapshot)) { backup<-file.path(A,paste0('Workbook_snapshot_',format(Sys.time(),'%Y%m%d_%H%M%S'),'.xlsx')); if(!file.rename(snapshot,backup)) warning('Could not archive existing workbook; it is a snapshot, not regenerated.') }
    message('CSV tables regenerated. For a fresh Excel workbook install.packages(\"writexl\") and rerun. Any previous workbook is archived as a snapshot in Extended_exports.')
  }
  writeLines(c(paste('Completed:',Sys.time()),'Source: completed Output; statistics unchanged.','Figures: ggplot2 / patchwork; tables: CSV, no rounding; optional writexl workbook.'),file.path(M,'EXPORT_STATUS.txt'))
  message('Manuscript-ready figures and supplementary CSV tables: ',M)
})
