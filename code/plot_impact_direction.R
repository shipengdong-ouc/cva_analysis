draw_direction <- function(dense_grid = FALSE) {
  direction_levels<-c("Negative","Neutral","Positive")
  endpoint_levels<-direction_endpoints
  point_region_order<-c("Bering Sea","Gulf of Mexico","US Northeast","California Current","US Southeast","Atlantic HMS")
  legend_order<-c("Bering Sea","Gulf of Mexico","US Northeast","US Southeast","California Current","Atlantic HMS")
  colors<-c("Bering Sea"="#56B4E9","Gulf of Mexico"="#E69F00","US Northeast"="#009E73",
    "California Current"="#CC79A7","US Southeast"="#D55E00","Atlantic HMS"="#0072B2")
  point_size<-1.62
  point_stroke<-.22*.9
  source_order<-csv(file.path(config_dir, "stock_display_order.csv"))
  data<-analysis$direction %>% left_join(source_order,by="stock_id",relationship="many-to-one") %>%
    mutate(region_order=match(assessment_group,point_region_order),
      source_record_id=coalesce(source_record_id,1000+match(stock_id,sort(unique(stock_id)))),
      endpoint=factor(endpoint,levels=endpoint_levels),
      response_sign=factor(response_sign,levels=direction_levels),
      cva_direction=factor(cva_direction,levels=direction_levels),
      x_cell=as.integer(response_sign),y_cell=as.integer(cva_direction),
      assessment_group=factor(assessment_group,levels=point_region_order)) %>%
    group_by(endpoint,x_cell,y_cell) %>% arrange(region_order,source_record_id,empirical_record_id,.by_group=TRUE) %>%
    mutate(cell_n=n(),position=row_number(),grid_row=(position-1L)%/%5L+1L,
      grid_column=(position-1L)%%5L+1L,n_grid_rows=ceiling(cell_n/5),row_n=pmin(5L,cell_n-(grid_row-1L)*5L),
      x=x_cell+(grid_column-(row_n+1)/2)*.135,
      y=y_cell+((n_grid_rows+1)/2-grid_row)*.145-.02) %>% ungroup()
  if (dense_grid) {
    assert(max(data$n_grid_rows) <= 6, "Dense cells require a new packing layout above six rows.")
    # Leave room for cell counts above the points.
    data <- data %>% mutate(grid_y_step = if_else(n_grid_rows > 4, .115, .145),
      y = if_else(n_grid_rows > 4, y_cell + .19 - (grid_row-1L)*grid_y_step, y))
  }
  counts<-analysis$counts %>% mutate(endpoint=factor(endpoint,levels=endpoint_levels),
    x=match(response_sign,direction_levels),y=match(cva_direction,direction_levels),
    background_fill=if_else(x==y,"#F2F2F2","#FFFFFF"),count_x=x+.41,count_y=y+.41)
  assert(all(abs(data$x-data$x_cell)<=.30 & abs(data$y-data$y_cell)<=if(dense_grid).40 else .24),
    "A point left the allocated grid area.")
  matrix_plot<-ggplot()+
    geom_rect(data=counts,aes(xmin=x-.5,xmax=x+.5,ymin=y-.5,ymax=y+.5),
      fill=counts$background_fill,colour="#D9D9D9",linewidth=.24)+
    geom_point(data=data,aes(x,y,fill=assessment_group),shape=21,size=point_size,stroke=point_stroke,
      colour="#333333",alpha=.92)+
    geom_text(data=counts,aes(count_x,count_y,label=count),family="Arial",size=7/ggplot2::.pt,
      hjust=1,vjust=1,colour="#333333")+
    facet_grid(.~endpoint,drop=FALSE)+
    scale_fill_manual(values=colors,limits=point_region_order,drop=FALSE)+
    scale_x_continuous(limits=c(.5,3.5),breaks=1:3,labels=direction_levels,expand=c(0,0))+
    scale_y_continuous(limits=c(.5,3.5),breaks=1:3,labels=direction_levels,expand=c(0,0))+
    coord_fixed(ratio=1.22,clip="off")+labs(x=NULL,y="Direction of climate impact")+
    theme_bw(base_family="Arial",base_size=7)+theme(
      text=element_text(family="Arial",size=7,colour="black"),
      axis.title.y=element_text(size=7,margin=margin(r=2.3)),axis.text=element_text(size=7,colour="black"),
      axis.text.x=element_text(margin=margin(t=1)),axis.ticks=element_line(colour="black",linewidth=.30),
      axis.ticks.length=unit(.9,"mm"),axis.line=element_blank(),panel.grid=element_blank(),
      panel.border=element_rect(colour="black",linewidth=.30),panel.spacing.x=unit(2,"mm"),
      strip.background=element_blank(),strip.text.x=element_blank(),legend.position="none",
      plot.margin=margin(.8,.8,.4,.8,unit="mm"))
  width<-178
  height<-68.1
  target_width <- 42.67819453274
  target_height <- 52.0775588048315
  measurement<-tempfile("direction-geometry-",fileext=".png")
  png(measurement,width=width,height=height,units="mm",res=600,type="cairo",family="Arial",bg="white")
  g<-ggplotGrob(matrix_plot)
  pc<-sort(unique(g$layout$l[grepl("^panel-",g$layout$name)]))
  insert_after<-max(g$layout$b[grepl("^axis-b-",g$layout$name)])
  g<-gtable_add_rows(g,unit(8.5,"mm"),pos=insert_after)
  titles<-list(expression("Sign of warming effect ("*italic("\u03b8")*")"),
    "Sign of historical\nMSY change", "Sign of projected\nMSY change")
  for(i in seq_along(endpoint_levels)) g<-gtable_add_grob(g,
    textGrob(titles[[i]],y=unit(.35,"npc"),gp=gpar(fontfamily="Arial",fontsize=7,lineheight=1)),
    t=insert_after+1L,l=pc[i],r=pc[i],name=paste0("x-title-",i),clip="off")
  g$widths[pc]<-unit(target_width,"mm")
  g$heights[unique(g$layout$t[grepl("^panel-",g$layout$name)])]<-unit(target_height,"mm")
  matrix_width<-sum(convertWidth(g$widths,"mm",valueOnly=TRUE))
  matrix_height<-sum(convertHeight(g$heights,"mm",valueOnly=TRUE))
  matrix_x<-.90;matrix_y<-height-1.2-matrix_height
  matrix_canvas<-cowplot::ggdraw(clip="off")+cowplot::draw_plot(g,x=matrix_x/width,y=matrix_y/height,
    width=matrix_width/width,height=matrix_height/height)
  print(matrix_canvas)
  label_width<-max(map_dbl(display_regions[legend_order],function(label)
    convertWidth(grobWidth(textGrob(label,gp=gpar(fontfamily="Arial",fontsize=7))),"mm",valueOnly=TRUE)))
  dev.off()
  image<-readPNG(measurement)
  dark<-apply(image[,,1:3],c(1,2),max)<.25
  clusters<-function(x) as.numeric(tapply(x,cumsum(c(TRUE,diff(x)>1)),mean))
  vertical<-clusters(which(colSums(dark)>nrow(dark)*.35))
  horizontal<-clusters(which(rowSums(dark)>ncol(dark)*.25 & seq_len(nrow(dark))<nrow(dark)*.90))
  assert(length(vertical)==6 && length(horizontal)==2,"Unable to measure the three matrix borders.")
  ppmm<-ncol(dark)/width
  panel_widths<-(vertical[c(2,4,6)]-vertical[c(1,3,5)])/ppmm
  panel_height<-diff(horizontal)/ppmm
  assert(max(abs(panel_widths-target_width))<.1 &&
    abs(panel_height-target_height)<.1,"Matrix physical dimensions changed.")
  legend_x<-vertical[6]/ppmm+2.4;legend_width<-width-legend_x-2
  legend_height<-29.5*.9;title_y<-28*.9
  first_gap<-5.16944444444445
  row_step<-4.71944444444444
  label_y<-title_y-first_gap-(seq_along(legend_order)-1)*row_step
  text_x<-min(7.2*.9,legend_width-label_width-.3);point_x<-text_x-2.2*.9
  legend_y<-height-horizontal[1]/ppmm-1.8-title_y
  legend_data<-tibble(assessment_group=factor(legend_order,levels=point_region_order),
    display_region=unname(display_regions[legend_order]),x_point=point_x,x_text=text_x,y=label_y)
  legend<-ggplot()+annotate("text",x=0,y=title_y,label="Region",hjust=0,vjust=.5,
      family="Arial",fontface="plain",size=7/ggplot2::.pt,colour="black")+
    geom_point(data=legend_data,aes(x_point,y,fill=assessment_group),shape=21,size=point_size,
      stroke=point_stroke,colour="#333333",alpha=.92)+
    geom_text(data=legend_data,aes(x_text,y,label=display_region),hjust=0,vjust=.5,
      family="Arial",fontface="plain",size=7/ggplot2::.pt,colour="black")+
    scale_fill_manual(values=colors,limits=point_region_order,drop=FALSE)+
    coord_cartesian(xlim=c(0,legend_width),ylim=c(0,legend_height),expand=FALSE,clip="off")+
    theme_void(base_family="Arial",base_size=7)+theme(legend.position="none",plot.margin=margin(0,0,0,0,unit="mm"))
  draw<-function() print(matrix_canvas+cowplot::draw_plot(legend,x=legend_x/width,y=legend_y/height,
    width=legend_width/width,height=legend_height/height))
  save_table(data,out(8,"plot_data.csv"))
  save_table(tibble(assessment_group=legend_order,display_name=unname(display_regions[legend_order]),
    colour=unname(colors[legend_order])),out(8,"region_color_crosswalk.csv"))
  export_direction(8, width, height, draw)
}
