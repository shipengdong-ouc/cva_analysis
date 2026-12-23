draw_forest <- function(number) {
  ids <- if(number==3) endpoints$endpoint[1:5] else if(number==5) endpoints$endpoint[6:7] else productivity_endpoints
  distribution <- number %in% c(3,5)
  models <- analysis$models %>% filter(model_framework=="region_fixed_lm",endpoint%in%ids)
  wrapped <- styles %>% transmute(predictor_id, display_label_wrapped = if (distribution) distribution_label else productivity_label)
  ord <- dictionary %>% filter(predictor_id%in%models$predictor_id) %>%
    left_join(analysis$models %>% filter(model_framework=="region_fixed_lm", endpoint==if(distribution) "historical_latitude" else "absolute_theta") %>%
                select(predictor_id,theta_or_lat_estimate=estimate),by="predictor_id") %>%
    left_join(analysis$models %>% filter(model_framework=="region_fixed_lm", endpoint==if(distribution) "historical_latitude" else "absolute_msy_change") %>%
                select(predictor_id,exposure_sort_estimate=estimate),by="predictor_id") %>%
    mutate(sort_coefficient=if_else(display_group=="Exposure subscores",exposure_sort_estimate,theta_or_lat_estimate),
           display_group=factor(display_group,levels=families),
           label_fontface=if_else(distribution & predictor_id%in%priority_attributes,"bold","plain")) %>%
    arrange(display_group,if_else(display_group==families[1],as.numeric(base_order),-sort_coefficient),base_order) %>%
    group_by(display_group)%>%mutate(family_display_rank=row_number())%>%ungroup()%>%
    mutate(figure_display_order=row_number()) %>% left_join(wrapped,by="predictor_id")
  assert(!anyNA(ord$display_label_wrapped), "Missing predictor label in predictors.csv.")
  titles <- if(number==3) c("Historical\nlatitude shift","Historical\ndepth shift","Southern\nrange edge","Northern\nrange edge","Proportion of\narea occupied") else
    if(number==5) c("Mid-century\nprojected shift","Absolute\nTHA change") else
      c("Absolute\nwarming effect (theta)", "Historical absolute\nMSY change",
        "Projected\nabsolute MSY change")
  grid_data <- crossing(endpoint=ids,predictor_id=ord$predictor_id)%>%
    left_join(models %>% select(endpoint,predictor_id,estimate,conf_low,conf_high,n,p_value,q_value),by=c("endpoint","predictor_id"))%>%
    left_join(ord,by="predictor_id")%>%
    mutate(endpoint=factor(endpoint,levels=ids),panel_title=factor(titles[match(endpoint,ids)],levels=titles),
      display_label_wrapped=factor(display_label_wrapped,levels=rev(ord$display_label_wrapped)))
  bounds<-map_dfr(ids,function(id) {
    x<-filter(models,endpoint==id)
    maximum<-max(abs(c(x$conf_low,x$conf_high)),na.rm=TRUE)*1.05
    if(!is.finite(maximum)||maximum==0)maximum<-1
    power<-10^floor(log10(maximum/2))
    candidates<-c(1,1.5,2,2.5,3,4,5,6,8,10)*power
    step<-min(candidates[candidates>=maximum/2])
    ticks<-(-2:2)*step; bound<-2.4*step

    tibble(endpoint=id,bound=bound,step=diff(ticks)[1],breaks=list(ticks))
  })
  anchors<-grid_data%>%group_by(endpoint,display_group)%>%slice_tail(n=1)%>%ungroup()%>%
    select(endpoint,panel_title,display_group,display_label_wrapped)%>%left_join(bounds,by="endpoint")%>%
    crossing(side=c(-1,1))%>%mutate(x=side*bound)
  break_fun<-function(limits) bounds$breaks[[which.min(abs(bounds$bound-max(abs(limits))))]]
  sep<-tibble(display_group=factor(families[1:2],levels=families),y=.5)
  p<-ggplot(grid_data,aes(estimate,display_label_wrapped,xmin=conf_low,xmax=conf_high))+
    geom_blank(data=anchors,aes(x,display_label_wrapped),inherit.aes=FALSE)+
    geom_vline(xintercept=0,colour="grey45",linewidth=.3,linetype="dashed")+
    geom_hline(data=sep,aes(yintercept=y),colour="grey45",linewidth=.28)+
    geom_errorbarh(height=0,colour="grey30",linewidth=.38,na.rm=TRUE)+
    geom_point(shape=16,size=1.7,colour="black",na.rm=TRUE)+
    facet_grid(rows=vars(display_group),cols=vars(panel_title),scales="free",space="free_y",
      switch="y",drop=FALSE,labeller=labeller(display_group=setNames(c("Overall score","Sensitivity attribute","Exposure factor"),families)))+
    scale_x_continuous(breaks=break_fun,labels=function(values) {
      labels<-format(values,trim=TRUE,scientific=FALSE)
      labels[!is.na(values)&values==0]<-"0"
      labels
    },expand=expansion(mult=0))+
    scale_y_discrete(limits=function(x) rev(ord$display_label_wrapped[ord$display_label_wrapped%in%x]),
      drop=TRUE,expand=expansion(add=.5))+
    labs(x="Standardized coefficient",y=NULL)+
    theme_bw(base_family="Arial",base_size=7)+theme(
      text=element_text(family="Arial",size=7,colour="black"),axis.text=element_text(size=7,colour="black"),
      axis.text.y=element_text(lineheight=.93,margin=margin(r=.5,unit="mm")),
      axis.text.x=element_text(margin=margin(t=1)),
      axis.title.x=element_text(margin=margin(t=1.5,unit="mm")),axis.line=element_line(linewidth=.3),
      axis.ticks=element_line(linewidth=.3),axis.ticks.length=unit(1,"mm"),panel.grid=element_blank(),
      panel.border=element_blank(),panel.spacing.x=unit(3,"mm"),panel.spacing.y=unit(0,"mm"),
      strip.background=element_blank(),strip.placement="outside",
      strip.text.x=element_text(size=8,face="bold",lineheight=.95,margin=margin(b=1.5,unit="mm")),
      strip.text.y.left=element_text(size=7,angle=90,colour="grey25",lineheight=.95,margin=margin(0)),
      plot.margin=margin(0,0,0,0,unit="mm"))
  measure_device()
  g<-ggplotGrob(p)
  lookup<-setNames(ord$label_fontface,ord$display_label_wrapped)
  theta_line_gap_mm<-NA_real_
  style<-function(x) {
    if(inherits(x,"text")) {
      selected<-as.character(x$label)%in%names(lookup)
      if(any(selected)) {
        font<-rep(1L,length(x$label));font[selected]<-ifelse(lookup[as.character(x$label)[selected]]=="bold",2L,1L)
        x$gp$fontface<-NULL;x$gp$font<-font
      }
      if(number==7 && identical(x$label,titles[1])) {
        theta_line_gap_mm<<-convertHeight(grobHeight(x)-grobHeight(editGrob(x,label="Absolute")),"mm",valueOnly=TRUE)
        x$label<-expression(bold("Absolute"),bold("warming effect (")*bolditalic("\u03b8")*bold(")"))
        x$y<-x$y+unit(c(.5,-.5)*theta_line_gap_mm,"mm")
      }
    }
    if(!is.null(x$grobs))x$grobs<-lapply(x$grobs,style)
    if(!is.null(x$children))for(i in seq_along(x$children))x$children[[i]]<-style(x$children[[i]])
    x
  }
  g<-style(g)
  strip_cols<-unique(g$layout$l[grepl("^strip-l",g$layout$name)])
  g$widths[strip_cols]<-unit(2.5,"mm");g$widths[strip_cols+1]<-unit(3.5,"mm")
  pc<-sort(unique(g$layout$l[grepl("^panel-",g$layout$name)]))
  g$widths[pc[1]-1]<-unit(35.8,"mm")
  g$layout$clip[grepl("^strip|^axis-l",g$layout$name)]<-"off"
  dev.off()
  width<-if(number==3)178 else if(number==7)144.2 else 110.4
  save_table(grid_data, out(number, "plot_grid.csv"))
  export_forest(number, width, 130, environment())
}

