# 한미반도체 프로젝트: 기본 OLS 다중회귀 + Holm 보정
# 최종 정리일: 2026-11-25. 표지 포함 11쪽 보고서의 계산 기준과 같다.
# 180개월, 설명변수 6개. 구인자료는 직종 범위 문제로 최종 회귀에 포함하지 않았다.
# 보고서 축약은 계산식·입력자료·분석 결과를 변경하지 않는다.
# RStudio: 재현자료 폴더를 작업 폴더로 지정한 뒤 source("hanmi_basic.R", encoding="UTF-8")
# 명령행: Rscript --vanilla hanmi_basic.R "재현자료 폴더"
# 최종 수치는 이 코드를 실행한 결과를 기준으로 한다. 추가 패키지는 필요 없다.

options(stringsAsFactors=FALSE,digits=17)
args<-commandArgs(trailingOnly=TRUE)
base<-if(length(args))normalizePath(args[1],mustWork=TRUE)else getwd()
input<-file.path(base,"input");output<-file.path(base,"R_results");figdir<-file.path(output,"figures")
dir.create(output,showWarnings=FALSE);dir.create(figdir,showWarnings=FALSE)
read_input<-function(n)read.csv(file.path(input,n),fileEncoding="UTF-8-BOM",check.names=FALSE)
save_table<-function(x,n)write.csv(x,file.path(output,paste0(n,".csv")),row.names=FALSE,fileEncoding="UTF-8",na="")
raw<-read_input("monthly_raw.csv");months<-substr(seq(as.Date("2011-09-01"),as.Date("2026-08-01"),by="month"),1,7)
ix<-match(months,raw$month);stopifnot(length(ix)==180,!anyNA(ix),!anyDuplicated(months))
growth<-function(column,lag=1)raw[[column]][ix]/raw[[column]][ix-lag]-1
y<-growth("stock")
x<-cbind(X1=growth("index"),X2=growth("patents"),X3=growth("fx"),X4=growth("exports",12),
         X5=(raw$rate[ix]-raw$rate[ix-1])/100,X6=growth("inventory"))
# 내부 0.10=10%. X5 원자료는 연% 금리이므로 전월 차이를 100으로 나눈다.
expected<-read_input("monthly_expected.csv")
stopifnot(identical(months,expected$month),all(is.finite(c(y,x))))
input_diff<-max(abs(cbind(y,x)-as.matrix(expected[,-1])));stopifnot(input_diff<1e-10)
save_table(data.frame(month=months,Y=y,x),"monthly_recomputed_decimal")
labels<-c("한미반도체 수익률","업종지수 수익률","특허 출원 증가율","원·달러 환율 변화율", "반도체 수출 증가율","금리 전월 대비 변화","반도체 재고 증가율")

# 기본 선형회귀. summary(lm)의 통상 표준오차·t검정·F검정을 사용한다.
# 여러 변수를 검사하는 점만 Holm 방식으로 보정한다. 절편은 보정 대상에서 제외.
fits<-list();parameters<-list();statistics<-list()
fit_model<-function(id,xx=x,mask=rep(TRUE,180),adjust=TRUE){
 f<-lm(Y~.,data=data.frame(Y=y[mask],xx[mask,,drop=FALSE]));s<-summary(f);co<-s$coefficients;ci<-confint(f)
 z<-model.matrix(f);vif<-sapply(2:ncol(z),function(j){u<-lm.fit(z[,-j,drop=FALSE],z[,j])$residuals;sum((z[,j]-mean(z[,j]))^2)/sum(u^2)})
 p<-data.frame(model=id,term=rownames(co),b=co[,1],se=co[,2],t=co[,3],p=co[,4],low=ci[,1],high=ci[,2],vif=c(NA,vif),p_holm=NA)
 if(adjust)p$p_holm[-1]<-p.adjust(p$p[-1],method="holm")
 fs<-s$fstatistic
 statistics[[id]]<<-data.frame(model=id,first=months[mask][1],last=tail(months[mask],1),n=nobs(f),k=length(coef(f)),
   r2=s$r.squared,adj_r2=s$adj.r.squared,rmse_pp=sqrt(mean(resid(f)^2))*100,residual_sd_pp=s$sigma*100,
   F=unname(fs[1]),p_F=pf(fs[1],fs[2],fs[3],lower.tail=FALSE))
 fits[[id]]<<-f;parameters[[id]]<<-p;invisible(f)
}
fit_model("M4",x[,1:4]);fit_model("M6")
main<-fits$M6;u<-resid(main)
save_table(data.frame(month=months,actual_pp=y*100,fitted_pp=fitted(main)*100,residual_pp=u*100),"monthly_fit")
save_table(data.frame(variable=c("Y",colnames(x)),name=labels,mean_pp=colMeans(cbind(y,x))*100,
 sd_pp=apply(cbind(y,x),2,sd)*100,min_pp=apply(cbind(y,x),2,min)*100,median_pp=apply(cbind(y,x),2,median)*100,
 max_pp=apply(cbind(y,x),2,max)*100,r_Y=cor(cbind(y,x))[,1]),"descriptives")
save_table(data.frame(variable=c("Y",colnames(x)),cor(cbind(y,x)),check.names=FALSE),"correlation")
save_table(data.frame(item=c("자료 개월 수","분석 열 결측 수","설명변수 VIF 최댓값","원자료 재계산 최대 차이"),
 value=c(180,sum(!is.finite(cbind(y,x))),max(parameters$M6$vif,na.rm=TRUE),input_diff)),"basic_checks")

# 시기별 기본 회귀. 3개 구간 × 6개 계수 = 18개 p값에 Holm을 적용.
periods<-list(c("2011-09","2016-08"),c("2016-09","2021-08"),c("2021-09","2026-08"))
gr<-numeric(3)
for(i in 1:3){mask<-months>=periods[[i]][1]&months<=periods[[i]][2];stopifnot(sum(mask)==60);fit_model(paste0("G",i),mask=mask,adjust=FALSE);gr[i]<-cor(y[mask],x[mask,1])}
gp<-unlist(lapply(parameters[paste0("G",1:3)],function(p)p$p[-1]),use.names=FALSE);gq<-p.adjust(gp,"holm")
for(i in 1:3)parameters[[paste0("G",i)]]$p_holm[-1]<-gq[((i-1)*6+1):(i*6)]
save_table(data.frame(model=paste0("G",1:3),r=gr),"group_correlation")

# 경기 회복 시기 비교는 회귀변수 추가가 아니라 전후 수익률의 단순 비교다.
peers<-read_input("peers_monthly.csv");pi<-match(months,peers$month)
proxy<-rowMeans(as.matrix(peers[pi,2:3])/as.matrix(peers[pi-1,2:3])-1)
# 같은 월별 기준으로 180개월 전체를 재구성한다. 공식 확정 월별표는 아니다.
duration<-read_input("cycle_duration_sources.csv");anchor<-read_input("cycle_anchor.csv")
month_id<-function(m)as.integer(substr(m,1,4))*12+as.integer(substr(m,6,7))-1L
month_text<-function(v)sprintf("%04d-%02d",v%/%12L,v%%12L+1L)
stopifnot(identical(as.integer(duration$reverse_order),1:7),identical(as.integer(duration$completed_months),c(14L,23L,15L,33L,15L,21L,27L)))
stopifnot(anchor$start_month=="2023-03",anchor$latest_month=="2026-08",anchor$latest_months==42)
intervals<-data.frame(phase="확장",first=anchor$start_month,last=anchor$latest_month,reported_months=anchor$latest_months,source_type="시작월 본문과 진행기간, 최근 추정치 포함")
last<-month_id(anchor$start_month)-1L
for(i in seq_len(nrow(duration))){
 first<-last-duration$completed_months[i]+1L
 intervals<-rbind(intervals,data.frame(phase=duration$phase[i],first=month_text(first),last=month_text(last),reported_months=duration$completed_months[i],source_type="완료 국면 월수 역산"));last<-first-1L
}
intervals<-intervals[order(intervals$first),];rownames(intervals)<-NULL
phase_code<-function(shift=0L){
 boundaries<-month_id(intervals$first[-1])+shift
 at<-findInterval(month_id(months),boundaries)+1L
 ifelse(intervals$phase[at]=="확장",1L,-1L)
}
phase<-phase_code();stopifnot(length(phase)==180,all(phase%in%c(-1L,1L)))
phase_monthly<-data.frame(month=months,phase=ifelse(phase==1,"확장","수축"),code=phase,earlier_code=phase_code(-1),later_code=phase_code(1),basis="한국은행 자료 기반 월별 재구성")
save_table(phase_monthly,"cycle_monthly")
intervals$sample_first<-pmax(intervals$first,min(months));intervals$sample_last<-pmin(intervals$last,max(months))
intervals$n<-intervals$mean_pp<-intervals$median_pp<-intervals$positive_pct<-intervals$stock_cum_pp<-intervals$index_cum_pp<-NA_real_
for(i in seq_len(nrow(intervals))){
 ids<-which(months>=intervals$sample_first[i]&months<=intervals$sample_last[i]);stopifnot(length(ids)>0)
 intervals$n[i]<-length(ids);intervals$mean_pp[i]<-mean(y[ids])*100;intervals$median_pp[i]<-median(y[ids])*100;intervals$positive_pct[i]<-mean(y[ids]>0)*100
 intervals$stock_cum_pp[i]<-(prod(1+y[ids])-1)*100;intervals$index_cum_pp[i]<-(prod(1+x[ids,1])-1)*100
}
stopifnot(sum(intervals$n)==180);save_table(intervals,"cycle_periods")
group_rows<-list();j<-1
for(shift in c(-1,0,1))for(code in c(-1L,1L)){
 ids<-which(phase_code(shift)==code)
 group_rows[[j]]<-data.frame(shift=shift,phase=ifelse(code==1,"확장","수축"),n=length(ids),mean_pp=mean(y[ids])*100,median_pp=median(y[ids])*100,positive_pct=mean(y[ids]>0)*100);j<-j+1
}
save_table(do.call(rbind,group_rows),"cycle_group_summary")
recover<-intervals$first[intervals$phase=="확장"]
cycle_rows<-list();cnt<-1L
for(first in recover){
 at<-match(first,months);stopifnot(!is.na(at))
 for(shift in c(-1,0,1))for(L in c(3,6,12))for(side in c("pre","post")){
  k<-at+shift;ids<-if(side=="pre")(k-L):(k-1)else k:(k+L-1)
  stopifnot(min(ids)>0,max(ids)<=180);cr<-function(v)(prod(1+v[ids])-1)*100
  cycle_rows[[cnt]]<-data.frame(recovery=first,shift=shift,window=L,side=side,first=months[min(ids)],last=months[max(ids)],n=length(ids),stock_pp=cr(y),index_pp=cr(x[,1]),proxy_pp=cr(proxy));cnt<-cnt+1L
 }
}
cycles<-do.call(rbind,cycle_rows);save_table(cycles,"cycle_windows")
six<-cycles[cycles$window==6,];sens<-merge(six[six$side=="pre",],six[six$side=="post",],by=c("recovery","shift","window"),suffixes=c("_pre","_post"))
sens$difference_pp<-sens$stock_pp_post-sens$stock_pp_pre;sens$post_higher<-sens$difference_pp>0
save_table(sens[,c("recovery","shift","stock_pp_pre","stock_pp_post","difference_pp","post_higher")],"cycle_boundary_sensitivity")

# 번외 분석: 2023년 주가 상승을 보고 추가로 궁금해진 AI·HBM 관련 흐름.
annual<-read_input("annual_financials.csv")
annual$stock_return_pp<-sapply(annual$year,function(v)(prod(1+y[substr(months,1,4)==as.character(v)])-1)*100)
annual$revenue_yoy_pp<-c(NA,diff(annual$revenue)/head(annual$revenue,-1)*100)
annual$profit_yoy_pp<-c(NA,diff(annual$operating_profit)/head(annual$operating_profit,-1)*100)
save_table(annual,"annual_comparison")
# 기본 여섯 변수에 이후 구분항과 업종 관계 변화항을 추가한 별도 OLS 비교.
# 업종의 중심은 전체180개월 평균으로 고정. AI만의 인과효과를 뜻하지 않는다.
post<-as.numeric(months>="2022-12");xc<-x[,1]-mean(x[,1]);xx<-cbind(x,post=post,industry_post=xc*post)
fit_model("AI6",xx,adjust=FALSE);fit_model("AI6cut",xx,months<="2025-04",adjust=FALSE)
for(id in c("AI6","AI6cut"))parameters[[id]]$p_holm[8:9]<-p.adjust(parameters[[id]]$p[8:9],"holm")

# 공시 전후는 실제 수익률과 비교 흐름을 넘은 수익률의 크기만 기술한다.
# 별도의 p값·신뢰구간 검정은 하지 않는다. CAR는 복리 원수익률과 구분한다.
dp<-read_input("daily_prices.csv");prices<-as.matrix(dp[,2:4]);dr<-prices[-1,,drop=FALSE]/prices[-nrow(prices),,drop=FALSE]-1
dates<-dp$date[-1];dy<-dr[,1];dx<-rowMeans(dr[,2:3]);events<-read_input("event_dates.csv")
erows<-list();efits<-list();curves<-list();ei<-1;ci<-1
for(i in seq_len(nrow(events))){
 ev<-events[i,];at<-match(ev$date,dates);train<-(at-150):(at-31);ef<-lm(dy[train]~dx[train]);b<-coef(ef)
 efits[[i]]<-data.frame(event=ev$id,first=dates[min(train)],last=dates[max(train)],n=length(train),alpha=b[1],beta=b[2],sd=summary(ef)$sigma)
 for(win in list(c(0,1),c(-1,1),c(0,5))){
  ids<-(at+win[1]):(at+win[2]);normal<-b[1]+b[2]*dx[ids];car<-sum(dy[ids]-normal)
  erows[[ei]]<-data.frame(event=ev$id,date=ev$date,kind=ev$kind,window=paste0("[",win[1],",",win[2],"]"),first=dates[min(ids)],last=dates[max(ids)],trading_days=length(ids),car=car,raw_return=prod(1+dy[ids])-1,proxy_return=prod(1+dx[ids])-1);ei<-ei+1
 }
 for(offset in -5:5){ids<-(at-5):(at+offset);curves[[ci]]<-data.frame(event=ev$id,offset=offset,car=sum(dy[ids]-b[1]-b[2]*dx[ids]));ci<-ci+1}
}
ers<-do.call(rbind,erows);save_table(ers,"event_windows_descriptive");save_table(do.call(rbind,efits),"event_fits");save_table(do.call(rbind,curves),"event_curves")

# 모의예측은 기존과 같은 OLS 점예측. 특허는 발표 지연 때문에 예측용에서 제외.
fx<-x[,c(1,3,4,5,6)]*100;fy<-y*100;fmodels<-list();fcoef<-list();validation<-list();vi<-1
forecast_fit<-function(cut,h){jj<-seq.int(h+1,cut);f<-lm(Y~.,data=data.frame(Y=fy[jj],fx[jj-h,,drop=FALSE]));list(b=coef(f),mean=mean(fy[jj]),n=length(jj),r2=summary(f)$r.squared)}
for(h in c(2,3)){
 hist<-list();hi<-1
 for(j in which(months>="2021-09")){
  m<-j-h;ff<-forecast_fit(m,h);pred<-sum(c(1,fx[m,])*ff$b);stopifnot(m<j,m>=h+1)
  rec<-data.frame(h=h,target=months[j],feature_month=months[m],training_last=months[m],n=ff$n,predicted=pred,actual=fy[j],baseline=ff$mean,error=fy[j]-pred,baseline_error=fy[j]-ff$mean)
  hist[[hi]]<-rec;validation[[vi]]<-rec;hi<-hi+1;vi<-vi+1
 }
 hh<-do.call(rbind,hist);ff<-forecast_fit(180,h);point<-sum(c(1,fx[180,])*ff$b);qs<-quantile(hh$error,c(.05,.95),type=7,names=FALSE)
 fmodels[[as.character(h)]]<-data.frame(h=h,target=if(h==2)"2026-10"else"2026-11",n=ff$n,prediction=point,baseline=ff$mean,training_r2=ff$r2,
 lower=point+qs[1],upper=point+qs[2],error_q05=qs[1],error_q95=qs[2],rmse=sqrt(mean(hh$error^2)),mae=mean(abs(hh$error)),direction=mean((hh$predicted>0)==(hh$actual>0)),baseline_rmse=sqrt(mean(hh$baseline_error^2)),baseline_mae=mean(abs(hh$baseline_error)),baseline_direction=mean((hh$baseline>0)==(hh$actual>0)),always_up=mean(hh$actual>0),oos_r2=1-sum(hh$error^2)/sum(hh$baseline_error^2))
 fcoef[[as.character(h)]]<-data.frame(h=h,term=names(ff$b),b=as.numeric(ff$b))
}
save_table(do.call(rbind,fmodels),"forecasts");save_table(do.call(rbind,fcoef),"forecast_coefficients");save_table(do.call(rbind,validation),"forecast_validation")
fp<-read_input("forecast_prices.csv");actual<-(fp$close[fp$month=="2026-10"]/fp$close[fp$month=="2026-09"]-1)*100
save_table(data.frame(target="2026-10",prediction=fmodels[['2']]$prediction,actual=actual,error=actual-fmodels[['2']]$prediction),"october_evaluation")
save_table(do.call(rbind,parameters),"coefficients");save_table(do.call(rbind,statistics),"model_statistics")
saveRDS(list(fits=fits,parameters=parameters,statistics=statistics,events=ers,forecasts=fmodels),file.path(output,"models.rds"))
capture.output(sessionInfo(),file=file.path(output,"sessionInfo.txt"))

# 그래프도 이 R 코드로 생성한다. 통계 검정의 유의성을 그림만으로 판단하지 않는다.
draw_png<-function(name,expr,width=1800,height=850){png(file.path(figdir,paste0(name,".png")),width=width,height=height,res=180,type="cairo",family="Malgun Gothic");on.exit(dev.off());par(mar=c(4.6,4.6,3,1),mgp=c(2.8,.8,0),cex=.95);force(expr)}
draw_png("eda",{
 par(mfrow=c(1,2));matplot(1:180,cbind(y,x[,1])*100,type="l",lty=1,col=c("#255B8C","#B66D42"),xlab="월",ylab="월별 수익률 (%)",xaxt="n",main="월별 수익률의 흐름")
 axis(1,at=c(1,49,97,145,180),labels=months[c(1,49,97,145,180)]);abline(h=0,col="grey80");legend("topleft",legend=labels[1:2],col=c("#255B8C","#B66D42"),lty=1,bty="n",cex=.72)
 hist(y*100,breaks=18,col="#A7BCD0",border="white",xlab="한미반도체 월별 수익률 (%)",ylab="개월 수",main="한미반도체 수익률 분포");abline(v=median(y)*100,col="#B66D42",lwd=2)
})
draw_png("diagnostics",{
 par(mfrow=c(1,2));plot(fitted(main)*100,u*100,pch=16,col="#477BA5",xlab="회귀식으로 계산한 수익률 (%)",ylab="잔차 (%p)",main="회귀식의 계산값과 잔차");abline(h=0,col="grey40")
 hist(u*100,breaks=18,col="#A7BCD0",border="white",xlab="잔차 (%p)",ylab="개월 수",main="잔차 분포")
})
draw_png("cycle",{
 cr<-cycles[cycles$window==6&cycles$shift==0,];z<-rbind(cr$stock_pp[cr$side=="pre"],cr$stock_pp[cr$side=="post"]);colnames(z)<-gsub("-","년 ",unique(cr$recovery),fixed=TRUE);colnames(z)<-paste0(colnames(z),"월")
 ylim<-range(c(0,z));ylim<-c(min(0,ylim[1])-diff(ylim)*.15,max(0,ylim[2])+diff(ylim)*.25)
 at<-barplot(z,beside=TRUE,col=c("#9AB2CA","#255B8C"),ylim=ylim,ylab="복리 누적수익률 (%)",cex.names=.8,main="재구성한 경기 회복 시작월 전후 6개월");abline(h=0,col="grey50");text(at,z,labels=sprintf("%.2f%%",z),pos=ifelse(z>=0,3,1),cex=.8);legend("topleft",c("직전 6개월","시작월 포함 6개월"),fill=c("#9AB2CA","#255B8C"),bty="n",cex=.85)
})

draw_png("company",{
 par(mfrow=c(1,2));z<-rbind(annual$revenue,annual$operating_profit)/1e8;colnames(z)<-annual$year
 barplot(z,beside=TRUE,col=c("#255B8C","#9AB2CA"),ylab="억원",main="연결 매출과 영업이익");legend("topleft",c("매출","영업이익"),fill=c("#255B8C","#9AB2CA"),bty="n",cex=.85)
 barplot(annual$stock_return_pp,names.arg=annual$year,col="#B66D42",ylab="연간 수익률 (%)",main="한미반도체 연간 주가 수익률");abline(h=0,col="grey50")
})
draw_png("events",{
 par(mfrow=c(1,2),mar=c(4,5.3,3,1));for(kind in c("NVIDIA","HBM계약")){
  r<-ers[ers$window=="[0,1]"&ers$kind==kind,];v<-r$car*100
  at<-barplot(rev(v),names.arg=rev(substr(r$date,3,10)),horiz=TRUE,col=ifelse(rev(v)>0,"#255B8C","#B66D42"),xlim=c(-9,11),las=1,xlab="2거래일 누적 추가 수익률 (%p)",main=if(kind=="NVIDIA")"NVIDIA 실적 발표 8건"else"한미반도체 계약 공시 6건",cex.names=.8)
  abline(v=0,col="grey50");text(rev(v),at,labels=sprintf("%.2f",rev(v)),pos=ifelse(rev(v)>=0,4,2),cex=.8)
 }
})
cat("완료: 기본 OLS + Holm; R",as.character(getRversion()),"\n")
cat("M6 R제곱",summary(main)$r.squared,"업종 계수",coef(main)[2],"\n")

# 엑셀 없이 결과를 읽을 수 있도록 주요 수치를 문장으로 저장한다.
# 수치를 직접 입력하지 않고 위에서 계산한 모형·비교 결과를 사용한다.
fnum<-function(v,d=2)formatC(v,format="f",digits=d)
fpval<-function(v)ifelse(v<0.001,"<0.001",fnum(v,3))
pg<-do.call(rbind,group_rows);pg<-pg[pg$shift==0,]
ep<-pg[pg$phase=="확장",];cp<-pg[pg$phase=="수축",]
mp<-parameters$M6;ms<-statistics$M6
sig<-which(mp$p_holm[-1]<0.05)
lines<-c(
 "한미반도체 최종 분석 결과 요약",
 "2026-11-25 정리 · 표지 포함 11쪽 보고서 기준",
 "",
 "1. 분석 자료와 방법",
 paste0("기간: ",months[1],"~",tail(months,1),", ",length(months),"개월."),
 "Y: 한미반도체 월별 수익률. X: 국내 반도체 업종지수·특허·환율·수출·금리·재고의 6개 지표.",
 "기본 OLS 다중회귀와 Holm 보정. X5는 금리 전월 대비 차이(%p)이며 증가율이 아니다.",
 "구인자료는 직종 범위가 달라 최종 회귀에 넣지 않았다.",
 "",
 "2. 주 분석 M6",
 paste0("R² ",fnum(ms$r2*100),"%, 조정 R² ",fnum(ms$adj_r2*100),"%, RMSE ",fnum(ms$rmse_pp),"%p."),
 paste0("Holm 보정 5% 기준에서 확인된 설명변수: ",if(length(sig))paste(labels[-1][sig],collapse=", ")else"없음","."),
 paste0("업종지수 계수 ",fnum(mp$b[2]),". 다른 다섯 변수가 같을 때 업종지수 수익률이 1%p 높은 달에 Y가 약 ",fnum(mp$b[2]),"%p 높게 계산됨."),
 "나머지 지표는 이 모형에서 뚜렷하게 확인하지 못했으며, 실제 관계가 전혀 없다는 뜻은 아니다.",
 "잔차 크기가 일정하지 않은 부분이 있어 기본 OLS의 p값·신뢰구간은 탐색적으로 해석한다.",
 "",
 "3. 반도체 경기 비교",
 "한국은행 자료 기반 월별 재구성이며, 한국은행이 직접 발표한 확정 월별표는 아니다.",
 paste0("확장기 ",ep$n,"개월의 평균 월수익률 ",fnum(ep$mean_pp),"%, 수축기 ",cp$n,"개월 ",fnum(cp$mean_pp),"%."),
 "경계월 ±1개월의 결과는 cycle_group_summary.csv와 cycle_boundary_sensitivity.csv에서 확인한다.",
 "시작월 직전 6개월과 시작월을 포함한 6개월의 복리 누적수익률 비교:",
 paste0("  ",sens$recovery[sens$shift==0],": 직전 ",fnum(sens$stock_pp_pre[sens$shift==0]),"%, 이후 ",fnum(sens$stock_pp_post[sens$shift==0]),"%."),
 "확장기 평균이 더 높았다는 결과를 회복 직후 항상 더 오른다는 규칙으로 해석하지 않는다.",
 "최근 확장은 진행 중이며 2026년 8월 자료는 추정치를 포함한다.",
 "",
 "4. 8월 지표로 10월 수익률을 모의예측",
 paste0("예측 ",fnum(fmodels[['2']]$prediction),"%, 실제 ",fnum(actual),"%."),
 paste0("과거 60개월의 방향 적중률 ",fnum(fmodels[['2']]$direction*100,1),"%, 매달 상승을 예상한 기준 ",fnum(fmodels[['2']]$always_up*100,1),"%."),
 "입력과 학습 수익률을 8월까지로 제한한 사후 시험이다. 당시 통계 수정 이력까지 완전히 재현한 실시간 예측은 아니다.",
 "11월 실제 월말 수익률은 정리일 현재 미확정이며 11쪽 보고서의 예측 결과 표에는 포함하지 않았다.",
 "",
 "5. 번외 AI·HBM 비교",
 paste0("전체 기간의 이후 구분항·업종 관계 변화항 Holm 보정 p값: ",paste(fpval(parameters$AI6$p_holm[8:9]),collapse=", "),"."),
 paste0("특허 공개 지연을 고려한 2025년 4월까지의 같은 두 항 보정 p값: ",paste(fpval(parameters$AI6cut$p_holm[8:9]),collapse=", "),"."),
 "기간에 따라 판단이 달라 AI만의 독립적인 영향이라고 확정하지 않는다. 공시 비교는 크기·방향만 기술한다.",
 "",
 "6. 정리",
 "업종·경기 흐름과의 관련성은 관찰했지만, 이 지표들만으로 미래 주가 방향을 쉽게 맞히지는 못했다.",
 "표지와 본문 분량을 줄였어도 계산식과 입력자료는 동일하다. 상세 표는 R_results의 CSV, 그림은 figures에 있다."
)
writeLines(enc2utf8(lines),file.path(output,"최종결과_요약.txt"),useBytes=TRUE)
cat("핵심 결과: R_results/최종결과_요약.txt\n")
