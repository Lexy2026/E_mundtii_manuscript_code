# Publication figure code. Set input_dir to the directory containing your CSVs.
input_dir <- "填写本地数据文件所在目录"
output_dir <- "outputs"

# Local inputs only; no experimental measurements or test results are embedded.
required_columns <- list(
 'Fig1A_main_source.csv'=c('Sample','Group','Enterococcus_reads','Total_bacterial_reads','Relative_abundance_pct','X'),
 'Enterococcus_group_summary.csv'=c('Group','n','Median','Q1','Q3'),
 'Fig1A_statistics.csv'=c('Comparison','Z','P','P_BH','Label','left','right'),
 'Fig1A_inset_source.csv'=c('Sample','Group','Enterococcus_reads','ASV','Percent'),
 'Supplementary_source.csv'=c('Sample','Group','Replicate','Genus','Percent'),
 'Supplementary_palette.csv'=c('Genus','Colour'),
 'Fig1E_vertical_ASV00001_em1_identity_source.csv'=c('ASV_ID','Strain_ID','Author_assigned_species','ASV_length','Alignment_length','Percent_identity','Query_coverage','Reliable_query_coverage','Mismatches','Gaps','Trusted_compared_pairs','Exact_match'),
 'Supplementary_ASV_heatmap_actual_abundance_source.csv'=c('ASV_ID','Sample','Group','Count','Bacterial_read_denominator','Relative_abundance_pct')
)
read_input_csv <- function(filename, data_dir=input_dir, ...) {
 path <- file.path(data_dir, filename)
 if(!file.exists(path))stop(sprintf("Missing input CSV: %s. Set input_dir to your local CSV directory.",path),call.=FALSE)
 x <- read.csv(file.path(data_dir, filename), ...)
 missing <- setdiff(required_columns[[filename]], names(x))
 if(length(missing))stop(sprintf("Input %s is missing columns: %s",filename,paste(missing,collapse=", ")),call.=FALSE)
 x
}
if(!dir.exists(input_dir))stop("Set input_dir at the top of publication_figures.R to an existing local CSV directory.",call.=FALSE)
missing_files <- names(required_columns)[!file.exists(file.path(input_dir,names(required_columns)))]
if(length(missing_files))stop(paste("Missing required input CSVs:",paste(missing_files,collapse=", ")),call.=FALSE)
required_packages <- c("ggplot2","svglite","ragg")
missing_packages <- required_packages[!vapply(required_packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing_packages))stop(paste("Install required R packages:",paste(missing_packages,collapse=", ")),call.=FALSE)
library(ggplot2);library(grid);library(svglite);library(ragg)
if(!dir.exists(output_dir)&&!dir.create(output_dir,recursive=TRUE))stop("Cannot create outputs directory.",call.=FALSE)

# 1. Enterococcus relative abundance and ASV composition
# Publication adaptation of the executed archive script; drawing expressions retained.
# Run from the extracted package directory. No analysis pipeline is called.


groups<-c('MBM','NBM','DBM');gc<-c('#659C72','#A3B65E','#699EA4')
ed<-read_input_csv('Fig1A_main_source.csv',check.names=FALSE)
es<-read_input_csv('Enterococcus_group_summary.csv',check.names=FALSE)
st<-read_input_csv('Fig1A_statistics.csv',check.names=FALSE)
il<-read_input_csv('Fig1A_inset_source.csv',check.names=FALSE)
stopifnot(nrow(ed)==18,nrow(es)==3,nrow(st)==3,nrow(il)==52)
cn<-c('ASV00001','ASV00209','ASV00259','Other ASVs')
positive_samples<-c(paste0('M',1:6),'N5',paste0('D',1:6))
cm<-matrix(NA_real_,13,4,dimnames=list(positive_samples,cn))
for(i in seq_len(nrow(il)))cm[il$Sample[i],il$ASV[i]]<-il$Percent[i]
stopifnot(!anyNA(cm),all(abs(rowSums(cm)-100)<1e-8))
ac<-c(ASV00001='#DD6C91',ASV00209='#8E9F08',ASV00259='#00A99A','Other ASVs'='#B0B0B0')
inset_x<-c(1:6,8,10:15)
draw_segment<-function(ylim,fig,bottom=FALSE){
 par(fig=fig,mar=c(0,0,0,0),new=TRUE,xaxs='i',yaxs='i',cex=.9)
 plot(NA,xlim=c(.5,3.5),ylim=ylim,axes=FALSE,ann=FALSE)
 segments(.5,0+max(0,ylim[1]),.5,ylim[2],lwd=.7)
 ticks<-if(bottom)seq(0,1,.2)else 96:100
 axis(2,at=ticks,las=1,lwd=.7,lwd.ticks=.7,tck=-.025,mgp=c(2,.45,0))
 if(bottom)axis(1,at=1:3,labels=groups,lwd=.7,lwd.ticks=.7,tck=-.03,mgp=c(2,.5,0))
 for(j in 1:3){
  z<-es[es$Group==groups[j],]
  if(z$Median>=ylim[1]&&z$Median<=ylim[2]){
   segments(j,z$Q1,j,z$Q3,lwd=1.8)
   segments(j-.11,c(z$Q1,z$Q3),j+.11,c(z$Q1,z$Q3),lwd=1.8)
   segments(j-.23,z$Median,j+.23,z$Median,lwd=2.3)
  }
 }
 q<-ed[ed$Relative_abundance_pct>=ylim[1]&ed$Relative_abundance_pct<=ylim[2],]
 # Exact 3-fold linear marker-size increase: previous cex=1.05 -> current cex=3.15.
 points(q$X,q$Relative_abundance_pct,pch=21,bg=gc[match(q$Group,groups)],col='black',cex=3.15,lwd=1.1)
 lowpair<-vapply(seq_len(nrow(st)),function(i)all(ed$Relative_abundance_pct[ed$Group%in%groups[c(st$left[i],st$right[i])]]<=1),TRUE)
 ids<-which(if(bottom)lowpair else !lowpair)
 for(b in seq_along(ids)){
  i<-ids[b];y<-if(bottom).89 else c(100.42,100.98)[b]
  tip<-if(bottom).025 else .12
  segments(st$left[i],y,st$right[i],y,lwd=.8,xpd=NA)
  segments(c(st$left[i],st$right[i]),y,c(st$left[i],st$right[i]),y-tip,lwd=.8,xpd=NA)
  text(mean(c(st$left[i],st$right[i])),y+if(bottom).045 else .15,st$Label[i],cex=1.05,xpd=NA)
  st$y[i]<<-y
 }
 b<-if(bottom)1 else 96;dy<-.012*diff(ylim)
 segments(c(.48,.52),b-dy,c(.51,.55),b+dy,xpd=NA,lwd=.8)
}
draw_main<-function(){
 par(family='Arial',ps=9,mar=c(0,0,0,0),xaxs='i',yaxs='i')
 plot.new()
 # Small below-zero padding displays full zero-valued markers; labelled data range remains 0-1%.
 draw_segment(c(-.065,1),c(.13,.66,.17,.47),TRUE)
 draw_segment(c(96,100),c(.13,.66,.54,.84),FALSE)
 par(fig=c(0,1,0,1),mar=c(0,0,0,0),new=TRUE);plot(NA,xlim=c(0,1),ylim=c(0,1),axes=FALSE,ann=FALSE)
 text(.026,.96,'A',font=2,cex=1.5)
 text(.035,.54,expression(paste('Relative abundance of ',italic('Enterococcus'),' (%)')),srt=90,cex=1)
 # Compact inset: 13 individual positive samples, full 0-100% scale, no group means.
 par(fig=c(.755,.985,.43,.70),mar=c(0,0,0,0),new=TRUE,cex=.76)
 plot(NA,xlim=c(.4,15.6),ylim=c(0,100),axes=FALSE,ann=FALSE)
 for(i in seq_len(nrow(cm))){
  top<-0
  for(j in seq_len(ncol(cm))){
   if(cm[i,j]>0)rect(inset_x[i]-.39,top,inset_x[i]+.39,top+cm[i,j],col=ac[j],border=NA)
   top<-top+cm[i,j]
  }
 }
 axis(2,at=c(0,50,100),las=1,lwd=.6,lwd.ticks=.6,tck=-.03,mgp=c(2,.35,0))
 mtext('Composition of\nEnterococcus ASVs (%)',side=2,line=2,cex=.75)
 text(c(3.5,8,12.5),-12,vapply(groups,function(g)sprintf('%s (%d/%d)',g,sum(ed$Group==g & ed$Enterococcus_reads>0),sum(ed$Group==g)),character(1)),cex=.95,xpd=NA)
 par(fig=c(.72,.999,.29,.385),mar=c(0,0,0,0),new=TRUE,cex=.76)
 plot.new();legend('center',legend=cn,fill=ac,border=NA,bty='n',ncol=2,cex=.85,x.intersp=.45,y.intersp=1.25)
}
name<-file.path(output_dir,'Enterococcus_relative_abundance_and_ASV_composition')
grDevices::cairo_pdf(paste0(name,'.pdf'),width=7.1,height=4.5,family='Arial',pointsize=9);draw_main();dev.off()
svglite::svglite(paste0(name,'.svg'),width=7.1,height=4.5,pointsize=9);draw_main();dev.off()
ragg::agg_png(paste0(name,'.png'),width=7.1,height=4.5,units='in',res=600,pointsize=9);draw_main();dev.off()


# 2. Gut microbiota genus composition
# Rebuild the retained supplementary plot from its exported source, not an internal RDS.
long<-read_input_csv('Supplementary_source.csv',check.names=FALSE)
long$Genus<-factor(long$Genus,levels=unique(long$Genus))
long$Group<-factor(long$Group,levels=groups)
colors<-read_input_csv('Supplementary_palette.csv',check.names=FALSE)
palette<-setNames(colors$Colour,colors$Genus)
stopifnot(all(levels(long$Genus)%in%names(palette)))
labels<-setNames(c('MBM\nNatural diet','NBM\nArtificial diet','DBM\nArtificial diet'),c('MBM','NBM','DBM'))
q<-ggplot(long,aes(factor(Replicate),Percent,fill=Genus))+geom_col(width=.93,colour='white',linewidth=.08)+facet_grid(~Group,labeller=as_labeller(labels))+scale_fill_manual(values=palette)+scale_y_continuous(breaks=c(0,25,50,75,100),expand=c(0,0))+coord_cartesian(ylim=c(0,100))+scale_x_discrete(expand=expansion(add=.15))+labs(x='Biological replicate',y='Relative abundance (%)',fill=NULL)+theme_classic(base_size=9,base_family='Arial')+theme(panel.border=element_rect(colour='black',fill=NA,linewidth=.4),axis.line=element_blank(),strip.background=element_blank(),strip.text=element_text(size=9),panel.spacing=grid::unit(2.5,'mm'),legend.position='bottom',legend.text=element_text(face='italic',size=7),legend.key.size=grid::unit(3,'mm'))+guides(fill=guide_legend(ncol=4,byrow=TRUE))
display<-function(x)as.expression(lapply(x,function(s)if(grepl('^Unclassified_',s))gsub('_',' ',s)else if(s=='Others')s else substitute(italic(a),list(a=s))))
q<-q+scale_fill_manual(values=palette,labels=display)
name<-file.path(output_dir,'Gut_microbiota_genus_composition')
grDevices::cairo_pdf(paste0(name,'.pdf'),width=7.2,height=4.6,family='Arial');print(q);dev.off()
svglite::svglite(paste0(name,'.svg'),width=7.2,height=4.6);print(q);dev.off()
ggsave(paste0(name,'.png'),q,width=7.2,height=4.6,dpi=600,device=ragg::agg_png)

# 3. Enterococcus ASV and em1 16S rRNA sequence identity
# Extracted from executed 17_two_requested_figures.R: final portrait E only.
# Data are fixed comparison results, not a new alignment.


figure_dir<-output_dir
core<-read_input_csv('Fig1E_vertical_ASV00001_em1_identity_source.csv')
stopifnot(nrow(core)==1,core$ASV_ID=='ASV00001',core$Strain_ID=='em1',
 core$ASV_length==377,core$Alignment_length==377,core$Query_coverage==100,
 core$Reliable_query_coverage==100,core$Percent_identity==100,
 core$Mismatches==0,core$Gaps==0,tolower(core$Exact_match)=='true')
pink<-'#DD6C91';teal<-'#278C7E'
gp <- function(size=8,col='#202629',face='plain')gpar(fontfamily='Arial',fontsize=size,col=col,fontface=face)
draw_identity <- function(){
 grid.newpage()
 grid.text('E',x=.045,y=.965,just=c('left','top'),gp=gp(13,face='bold'))
 grid.text('16S rRNA sequence comparison',x=.5,y=.885,gp=gp(9.3))
 grid.text(as.character(core$ASV_ID),x=.5,y=.785,gp=gp(9,face='bold'))
 # Sparse connectors are schematic correspondence marks, not one line per nucleotide.
 grid.segments(x0=seq(.145,.855,length.out=31),x1=seq(.145,.855,length.out=31),y0=.665,y1=.505,gp=gpar(col='#BBC3C4',lwd=.45))
 grid.rect(x=.5,y=.710,width=.76,height=.085,gp=gpar(fill=pink,col=NA))
 grid.rect(x=.5,y=.460,width=.76,height=.085,gp=gpar(fill=teal,col=NA))
 grid.text(sprintf('%d bp',core$ASV_length),x=.5,y=.710,gp=gp(9,face='bold'))
 grid.text(sprintf('%d bp',core$ASV_length),x=.5,y=.460,gp=gp(9,col='white',face='bold'))
 grid.text(bquote(italic(.(sub('^Enterococcus ', 'E. ',as.character(core$Author_assigned_species))))~.(as.character(core$Strain_ID))),x=.5,y=.380,gp=gp(9))
 grid.text(sprintf('%g%% sequence identity',core$Percent_identity),x=.5,y=.235,gp=gp(12,face='bold'))
 grid.text(sprintf('%d/%d bp \u00b7 %d mismatches \u00b7 %d gaps',core$Trusted_compared_pairs-core$Mismatches,core$ASV_length,core$Mismatches,core$Gaps),x=.5,y=.165,gp=gp(7.6))
}

export <- function(draw,name,width_mm,height_mm){
 w<-width_mm/25.4;h<-height_mm/25.4
 cairo_pdf(file.path(figure_dir,paste0(name,'.pdf')),width=w,height=h,family='Arial');draw();dev.off()
 svglite(file.path(figure_dir,paste0(name,'.svg')),width=w,height=h);draw();dev.off()
 ragg::agg_png(file.path(figure_dir,paste0(name,'.png')),width=w,height=h,units='in',res=600,background='white');draw();dev.off()
}
export(draw_identity,'Enterococcus_ASV_em1_16S_rRNA_sequence_identity',88,110)

# 4. Enterococcus ASV relative abundance heatmap
# Extracted from executed 19_heatmap_pink_palette.R: latest pink heatmap only.


d<-read_input_csv('Supplementary_ASV_heatmap_actual_abundance_source.csv',colClasses='character',check.names=FALSE)
asv_order<-c('ASV00001','ASV00209','ASV00259')
sample_order<-c(paste0('M',1:6),paste0('N',1:6),paste0('D',1:6))
stopifnot(nrow(d)==54,identical(d$ASV_ID,rep(asv_order,each=18)),
 identical(d$Sample,rep(sample_order,3)))
formal <- read_input_csv('Supplementary_palette.csv')
base_pink <- formal$Colour[formal$Genus=='Enterococcus']
stopifnot(identical(base_pink,'#D97AAE'))
# Use the actual formal Enterococcus color as the midpoint anchor.
stops <- c('#F8E4EF','#F1BDD8',base_pink,'#CD5799','#A82E72')
palette <- grDevices::colorRampPalette(stops)(256)
v <- as.numeric(d$Relative_abundance_pct)
stopifnot(all(is.finite(v)),all(v>=0))
positive <- v[v>0]
color_limits <- c(10^floor(log10(min(positive))),10^ceiling(log10(max(positive))))
stopifnot(identical(color_limits,c(.01,100)))
fill <- rep('#F0F0F0',length(v));pos <- v>0
frac <- (log10(v[pos])-log10(color_limits[1]))/diff(log10(color_limits))
stopifnot(all(frac>=0),all(frac<=1))
fill[pos] <- palette[pmax(1,pmin(256,1+floor(frac*255)))]
d$Display_fill <- fill
heat_source <- d
draw_heatmap <- function(){
 grid.newpage()
 left<-.17;right<-.98;gap<-.014;gw<-(right-left-2*gap)/3;cw<-gw/6
 top<-.82;bottom<-.43;rh<-(top-bottom)/3
 for(g in seq_along(c('MBM','NBM','DBM'))){
  gx<-left+(g-1)*(gw+gap)
  grid.text(c('MBM','NBM','DBM')[g],x=gx+gw/2,y=.91,gp=gp(9,face='bold'))
  grid.segments(x0=gx,x1=gx+gw,y0=.86,y1=.86,gp=gpar(col='#BCC6C4',lwd=.5))
  for(j in 1:6){
   s<-sample_order[(g-1)*6+j];xx<-gx+(j-.5)*cw
   grid.text(s,x=xx,y=.37,gp=gp(7.5))
   for(i in 1:3){
    z<-heat_source[heat_source$ASV_ID==asv_order[i] & heat_source$Sample==s,]
    grid.rect(x=xx,y=top-(i-.5)*rh,width=cw,height=rh,gp=gpar(fill=z$Display_fill,col='white',lwd=.8))
   }
  }
 }
 for(i in 1:3)grid.text(asv_order[i],x=left-.018,y=top-(i-.5)*rh,just='right',gp=gp(8))
 # A separate zero swatch prevents log10(0) and keeps nondetection explicit.
 grid.text('Relative abundance (%)',x=.56,y=.245,gp=gp(8))
 grid.rect(x=.195,y=.165,width=.018,height=.035,gp=gpar(fill='#F0F0F0',col='#D9DEDD',lwd=.5))
 grid.text('0',x=.213,y=.165,just='left',gp=gp(7))
 x0<-.32;x1<-.86;n<-256
 for(i in seq_len(n))grid.rect(x=x0+(i-.5)*(x1-x0)/n,y=.165,width=(x1-x0)/n+.0007,height=.035,gp=gpar(fill=palette[i],col=NA))
 ticks<-10^seq(log10(color_limits[1]),log10(color_limits[2]))
 tx<-x0+(log10(ticks)-log10(color_limits[1]))/diff(log10(color_limits))*(x1-x0)
 grid.segments(x0=tx,x1=tx,y0=.145,y1=.13,gp=gpar(col='#596561',lwd=.45))
 grid.text(format(ticks,scientific=FALSE,trim=TRUE),x=tx,y=.095,gp=gp(7))
}
name<-'Enterococcus_ASV_relative_abundance_heatmap'
w<-183/25.4;h<-65/25.4
cairo_pdf(file.path(output_dir,paste0(name,'.pdf')),width=w,height=h,family='Arial');draw_heatmap();dev.off()
svglite(file.path(output_dir,paste0(name,'.svg')),width=w,height=h);draw_heatmap();dev.off()
ragg::agg_png(file.path(output_dir,paste0(name,'.png')),width=w,height=h,units='in',res=600,background='white');draw_heatmap();dev.off()

# 5. Optional Enterococcus statistics function: never called automatically
# Explicit future use only: result <- enterococcus_statistics()
enterococcus_statistics <- function(data_dir=input_dir) {
 if(!requireNamespace('dunn.test',quietly=TRUE))stop('Install dunn.test 1.3.7')
 d<-read_input_csv('Fig1A_main_source.csv',data_dir=data_dir,check.names=FALSE)
 grp<-factor(d$Group,levels=c('MBM','NBM','DBM'))
 stopifnot(nrow(d)==18,all(table(grp)==6))
 dunn.test<-dunn.test::dunn.test
stats3<-function(v,label){
 kw<-kruskal.test(v,grp)
 dt<-capture.output(z<-dunn.test(v,grp,method='bh',altp=TRUE,kw=FALSE,list=TRUE))
 list(kw=data.frame(Metric=label,H=unname(kw$statistic),df=unname(kw$parameter),P=kw$p.value),pair=data.frame(Metric=label,Comparison=z$comparisons,Z=z$Z,P=z$altP,P_BH=stats::p.adjust(z$altP,method='BH')))
}
 stats3(d$Relative_abundance_pct,'Enterococcus')
}
