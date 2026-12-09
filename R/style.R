# Visual specification derived from the supplied figure reference.
# Discrete cell identities share colours across embeddings and tissue maps.
reference_cells <- c(Granulosa='#6480B5', Oocyte='#C7BC19',
  Endothelial='#EC4B79', Smooth_muscle='#D89B1C', Immune='#79AB35',
  T_NK='#3B9E85', Epithelial='#80AAA4', Stromal='#B85D2E',
  Uncertain='#B8B8B8', Unknown='#B8B8B8')
NPG <- c('#E64B35','#4DBBD5','#00A087','#3C5488','#F39B7F',
         '#8491B4','#91D1C2','#DC0000','#7E6148','#B09C85')
group_colours <- c(NOR='#4DBBD5',DOR='#E64B35',Control='#4DBBD5',Insomnia='#E64B35')
expression_colours <- c('#D3D3D3','#B39AFF','#7149E8','#2700FF')
# Similar low-to-high progression to the spatial feature panels, without rainbow.
spatial_colours <- c('#F4F0F7','#C9B2D9','#8C6BB1','#DD5182','#E64B35','#F7D58B')
reference_theme <- function(base_size=8) {
  ggplot2::theme_classic(base_size=base_size,base_family='Helvetica') +
    ggplot2::theme(plot.title=ggplot2::element_text(face='bold',size=base_size+1),
      axis.line=ggplot2::element_line(linewidth=.35),
      axis.ticks=ggplot2::element_line(linewidth=.3),
      legend.title=ggplot2::element_text(size=base_size),
      legend.text=ggplot2::element_text(size=base_size-1),
      strip.background=ggplot2::element_blank(),
      strip.text=ggplot2::element_text(face='bold'),
      plot.background=ggplot2::element_rect(fill='white',colour=NA))
}
celltype_palette <- reference_cells
theme_nature <- reference_theme
save_reference <- function(p, stem, width=183, height=125) {
  ggplot2::ggsave(paste0(stem,'.pdf'),p,width=width,height=height,units='mm',device=grDevices::pdf,family='Helvetica',useDingbats=FALSE)
  ggplot2::ggsave(paste0(stem,'.png'),p,width=width,height=height,units='mm',dpi=300,device=ragg::agg_png,bg='white')
  ggplot2::ggsave(paste0(stem,'.svg'),p,width=width,height=height,units='mm',device=svglite::svglite,bg='white')
}
