# Synthetic stand-in for the Ibex data, only to test the scripts end to end (shapes and names as on Ibex).
set.seed(42);out<-commandArgs(TRUE)[1];dir.create(file.path(out,"data/raw"),recursive=TRUE,showWarnings=FALSE)
dd<-file.path(out,"experiments/fam/data");dir.create(dd,recursive=TRUE,showWarnings=FALSE)
regs<-list("Central RS"=c("RedSea",8),"North RS"=c("RedSea",6),"South RS"=c("RedSea",12),Equatorial=c("Pacific",1),Hawiian=c("Pacific",2),Mariana=c("Pacific",2),NWHI=c("Pacific",1.6),Samoa=c("Pacific",2))
raw<-list();mod<-list();cid<-0
for(r in names(regs)){oc<-regs[[r]][1];A<-as.numeric(regs[[r]][2]);rs<-oc=="RedSea"
  cruises<-if(rs)list(c(NA,"2011-10-01",4,3)) else list(c(sprintf("HA%02d01",10+match(r,names(regs))),"2010-02-01",3,2),c(sprintf("HI%02d05",10+match(r,names(regs))),"2013-09-01",3,2))
  for(cr in cruises){lev<-rnorm(1,0,0.3);for(di in seq_len(as.integer(cr[3]))){date<-as.Date(cr[2])+3*di;dl<-rnorm(1,0,0.15)
    for(ci in seq_len(as.integer(cr[4]))){cid<-cid+1;id<-if(is.na(cr[1]))sprintf("RS%03d",cid) else sprintf("%s%03d",cr[1],cid)
      z<-1:150;zt<-runif(1,50,110);Ts<-if(rs)28+rnorm(1) else 26+rnorm(1);T<-Ts-6*(1+tanh((z-zt)/15))/2;mld<-max(5,zt-30+rnorm(1,0,5))
      amp<-log(A)+lev+dl+0.3*(zt-80)/30+rnorm(1,0,0.2);zc<-zt+10
      y<-amp*exp(-0.5*((z-zc)/22)^2)+as.numeric(arima.sim(list(ar=0.9),150,sd=0.05));y<-y-mean(y[5:15])
      sal<-if(rs)rep(NA,150) else 35+0.5*(1+tanh((z-zt)/15))/2;sig<-if(rs)rep(NA,150) else 22+3*(1+tanh((z-zt)/15))/2
      surf<-10^rnorm(1,if(rs)-0.7 else -1.2,0.2);loc<-paste0("L",r)
      enso<-c("Neutral","ElNino","LaNina")[1+(as.numeric(format(date,"%Y"))%%3)]
      raw[[id]]<-data.frame(LocationCode=loc,Region.x=r,DeepCTDID=id,UTCDate.x=paste(date,"10:00:00"),Depth_m=z,Temp_DegC=T,Saln_PSU=sal,Density_Sigmat=sig,
        DO_mL_per_L=4.5+0.8*exp(-0.5*((z-zc+10)/20)^2)-1.5*(z>zt),Chl=surf*exp(y),lat=if(rs)20+rnorm(1) else 15+rnorm(1),lon=if(rs)38+rnorm(1) else -160+rnorm(1),Pressure_db=z*1.01)
      key<-paste(loc,r,id,oc,as.character(date),sep="\034")
      mod[[id]]<-data.frame(cast_key=key,depth=z,chl_norm=exp(y)-1,Region=r,Ocean=oc,enso=enso,date=date,MLD_temp_MIX=mld,log10_distance=log10(runif(1,0.5,40)))}}}}
raw<-do.call(rbind,raw);mod<-do.call(rbind,mod)
write.csv(raw,file.path(out,"data/raw/CTD_NOAA_WHOI_KAUST.csv"))
saveRDS(mod,file.path(dd,"primary_p100_all.rds"));for(f in c("primary_p75_frozen","primary_validation","primary_reserve"))saveRDS(mod[1:10,],file.path(dd,paste0(f,".rds")))
cat("mock casts",length(unique(mod$cast_key)),"rows",nrow(mod),"\n")
