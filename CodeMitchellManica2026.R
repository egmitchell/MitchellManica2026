####
#load libraries needed
install.packages(fitdistrplus)
install.packages(mclust)
install.packages(methods)
install.packages(plyr)
install.packages(selectspm)
install.packages(spatstat)
install.packages(spatstat.utils)
install.packages(VGAM)
install.packages(XML)
install.packages(ggplot2)
install.packages(RColorBrewer)

library(fitdistrplus)
library(mclust)
library(methods)
library(plyr)
library(selectspm)
library(spatstat)
library(spatstat.utils)
library(VGAM)
library(XML)
library(ggplot2)
library(RColorBrewer)
library(onpoint) #to get the rojas plots
library(ggpubr)#to arrange ggplots in grids

######
source("MitchellManica2026CodeFunctions.R")

##############################################################################################################################################################



#########################

#input species level data 
#Note Bed B data isn't included due to risks from fossil theft soI  (so numbers would need to be reduced to 17). Data avaliable on request. 
ic.data<-list()

data.input.fn<-list.files("Data")
data.win.fn<-list.files("windows")

for(i in 1:length(data.input.fn)) 
{
	ic.data[[i]]<-read.delim(paste("Data/",data.input.fn[i],sep="")) 
}

ic.win<-list()
for(i in 1:length(data.win.fn)) 
{
	ic.win[[i]]<-read.delim(paste("windows/",data.win.fn[i],sep=""))
}

names(ic.win)<-data.win.fn

ic.win.ord<-list(ic.win$windowBB.txt,ic.win$windowBB.txt,ic.win$windowBB.txt,ic.win$windowBC.txt,ic.win$windowD.txt,ic.win$windowD.txt,ic.win$windowD.txt,ic.win$windowE.txt,ic.win$windowE.txt,ic.win$windowE.txt,ic.win$windowE.txt,ic.win$windowE.txt,ic.win$windowE.txt,ic.win$windowE.txt,ic.win$windowG.txt,ic.win$windowH14.txt,ic.win$windowLMP.txt,ic.win$windowLMP.txt,ic.win$windowLMP.txt,ic.win$windowStS.txt,ic.win$windowEthect.txt)

#create ppp

ic.species.final<-list()
for(i in 1:length(data.input.fn))
{
	#plot(ic.data[[i]][,1:2])
	win.ic<-owin(poly=ic.win.ord[[i]])
	ic.species.final[[i]]<-ppp(ic.data[[i]][,1],ic.data[[i]][,2],marks=ic.data[[i]][,3],window=win.ic)
	paste(i)

}

names(ic.data)<-data.input.fn
names(ic.species.final)<-data.input.fn


#extract the needed variables from the spatial patterns and data
res.ic<-as.data.frame(get.all.ic.info.check(ic.species.final))
rownames(res.ic)<-names(ic.species.final)

#Remove the non-aggregated populations, namely BC Fractofusus and G Bradgatia
res.ic.ch<-res.ic[-c(4,15),]

###


#from plotting the PCFs (see below code) we visually identify intraspecific competition as follows:
ic.seg<-c(1,1,0,0,1,0,0,0,0,1,1,0,0,0,1,0,0,1,1,1,1)


names(ic.seg)<-names(ic.species.final)
##

notseg<-res.ic[ic.seg==0,5]
seg<-res.ic[ic.seg==1,5]
wilcox.test(notseg,seg)

####
mypalette<-brewer.pal(11,"Spectral")
mypalette12<-c(mypalette,"midnightblue")

iqr.boxplot<-ggplot(as.data.frame(cbind(ic.seg,res.ic)),aes(factor(ic.seg),res.ic[,5]))

iqr.boxplot + geom_boxplot(width=0.5) + geom_jitter(height = 0, width = 0.1,size=5)+theme_classic() +
  xlab("Segregation Present")+
  ylab("Isotropy (IQR)")


#ediacaran example Directional plots
par(mfrow=c(5,1),mai=c(0.1,0.1,0.1,0.1))

rose(pairorient(ic.species.final$ZPopulationData_E_Thectardis,0,0.2,sigma=20,unit="degree"),col=mypalette[1],main="ZPopulationData_E_Thectardis")
rose(pairorient(ic.species.final$PopulationData_D_Bradgatia,0,0.2,sigma=20,unit="degree"),col=mypalette[3],main="PopulationData_D_Bradgatia")
rose(pairorient(ic.species.final$PopulationData_G_Bradgatia,0,0.2,sigma=20,unit="degree"),col=mypalette[5],main="PopulationData_G_Bradgatia")
rose(pairorient(ic.species.final$PopulationData_LMP_Beothukis,0,0.2,sigma=20,unit="degree"),col=mypalette[8],main="$PopulationData_LMP_Beothukis")
rose(pairorient(ic.species.final$PopulationData_H14_Fractofusus,0,0.2,sigma=20,unit="degree"),col=mypalette[11],main="PopulationData_H14_Fractofusus")


#### Regressions check below matches to the table

fit.lm.ch<-list()
fit.lm.ch[[1]]<-(lm(res.ic.ch$`1-MinPCF`~res.ic.ch$PerInSmallest+res.ic.ch$IQR))
fit.lm.ch[[2]]<-(lm(res.ic.ch$`1-MinPCF`~res.ic.ch$clusterRadius))
fit.lm.ch[[3]]<-(lm(res.ic.ch$`1-MinPCF`~res.ic.ch$PerInSmallest))
fit.lm.ch[[4]]<-(lm(res.ic.ch$`1-MinPCF`~res.ic.ch$IQR))
fit.lm.ch[[5]]<-(lm(res.ic.ch$`1-MinPCF`~res.ic.ch$`ClusterSize/maxHeight`))


reg.table.ch<-matrix(NA,5,5)
colnames(reg.table.ch)<-c("R2","AdjR2","p","AIC","delta AIC")
for(i in 1:5)
{
	reg<-summary(fit.lm.ch[[i]])
	reg.p<-1-pf(reg$fstatistic[1],reg$fstatistic[2],reg$fstatistic[3])
	reg.table.ch[i,1]<-reg[[8]]
	reg.table.ch[i,2]<-reg[[9]]
	reg.table.ch[i,3]<-reg.p
	reg.table.ch[i,4]<-AIC(fit.lm.ch[[i]])
	reg.table.ch[i,5]<-reg.table.ch[i,4]+23.957062

}
row.names(reg.table.ch)<-c("PerS+IQR","ClusterRadius","PerS","IQR","NormCR")

round(reg.table.ch,4)

write.table(reg.table.ch,"reg.table.ch.txt",sep="\t")

####
##need to check table for all to ensure its correct


## Sensitivity analyses
res.ic.pcf.smoothing.min.all<-get.ic.pcf.smoothing.min.all(ic.species.final)
res.ic.pcf.all<-res.ic.pcf.smoothing.min.all
res.ic.pcf.all.ch<-res.ic.pcf.all[-c(4,15),]
res.ic.pcf.all.ch.1<-res.ic.pcf.all.ch[res.ic.ch[,9]>0,]
res.ic.ch.1<-res.ic.ch[res.ic.ch[,9]>0,]


smoothing.regs.all.iqr<-matrix(NA,12,4)
colnames(smoothing.regs.all.iqr)<-c("R2","AdjR2","p","AIC")
for(i in 1:12)
{
	reg<-summary(lm(res.ic.pcf.all.ch[,i]~res.ic.ch[,5]))
	reg.p<-1-pf(reg$fstatistic[1],reg$fstatistic[2],reg$fstatistic[3])
	smoothing.regs.all.iqr[i,1]<-reg[[8]]
	smoothing.regs.all.iqr[i,2]<-reg[[9]]
	smoothing.regs.all.iqr[i,3]<-reg.p
	smoothing.regs.all.iqr[i,4]<-AIC(lm(res.ic.pcf.all.ch[,i]~res.ic.ch[,5]))

}

smoothing.regs.all.iqr.1<-matrix(NA,12,4)
colnames(smoothing.regs.all.iqr.1)<-c("R2","AdjR2","p","AIC")
for(i in 1:12)
{
	reg<-summary(lm(res.ic.pcf.all.ch.1[,i]~res.ic.ch.1[,5]))
	reg.p<-1-pf(reg$fstatistic[1],reg$fstatistic[2],reg$fstatistic[3])
	smoothing.regs.all.iqr.1[i,1]<-reg[[8]]
	smoothing.regs.all.iqr.1[i,2]<-reg[[9]]
	smoothing.regs.all.iqr.1[i,3]<-reg.p
	smoothing.regs.all.iqr.1[i,4]<-AIC(lm(res.ic.pcf.all.ch.1[,i]~res.ic.ch.1[,5]))

}

write.table(smoothing.regs.all.iqr,"smoothing.regs.all.iqr",sep="\t")
write.table(smoothing.regs.all.iqr.1,"smoothing.regs.all.iqr.1.txt",sep="\t")

####################

#Plot regresions

BeddingPlanes.ch<-c(rep("Bed B",3), rep("D surface",3),rep("E surface",7), "H14",rep("Lower Mistaken Point",3),"St Shotts","E surface")
Taxa.ch<-c("Charnia","Charniodiscus sp.","Primocandelabrum boytoni", "Bradgatia","Fractofusus","Pectinifrons","Beothukis","Bradgatia","Charniodiscus procerus","Charniodiscus spinosus","Fractofusus","Plumeropriscum","Primocandelabrum","Fractofusus","Beothukis","Culmofrons","Ostrich Feather","Charnia", "Thectardis")
res.ic.names.ch<-cbind(BeddingPlanes.ch,Taxa.ch,res.ic.ch)

fit.iqr.ch<-(lm(res.ic.ch[,9]~res.ic.ch[,5]))
fit.perS.ch<-(lm(res.ic.ch[,9]~res.ic.ch[,4]))
###########

plot.iqr.ch<- ggplot(res.ic.names.ch, aes(x=IQR, y=-`1-MinPCF`+1)) + 
     geom_point(aes(colour=factor(Taxa.ch), shape=factor(BeddingPlanes.ch),size=1.5), show.legend = FALSE) + 
     geom_smooth(method=lm, colour="black") +
     annotate("text", x=0.001, y=0.50, label=paste("p=",round(summary(fit.iqr.ch)[[4]][2,4],4)," R2=",round(summary(fit.iqr.ch)[[9]],4))) + 
     theme_classic()+
          scale_color_manual(values=c("red4",mypalette,"darkslateblue","navy","black"),guide = guide_legend(label.theme = element_text(face = "italic")))+ 
  labs(x = "Isotropy (IQR)", y = "PCF minimum")+
  theme(axis.title.x = element_text(face = "bold"),    axis.title.y = element_text(face = "bold"))+
  labs(colour="Taxa",shape="Bedding Plane")
     
plot.PerS.ch<- ggplot(res.ic.names.ch, aes(x=PerInSmallest, y=`1-MinPCF`+1)) + 
     geom_point(aes(colour=factor(Taxa.ch), shape=factor(BeddingPlanes.ch),size=1.5), show.legend = FALSE) + 
     geom_smooth(method=lm, colour="black") +
     annotate("text", x=0.25, y=0.80, label=paste("p=",round(summary(fit.perS.ch)[[4]][2,4],4)," R2=",round(summary(fit.perS.ch)[[9]],4))) + 
     theme_classic()+
          scale_color_manual(values=c("red4",mypalette,"darkslateblue","navy","black"),guide = guide_legend(label.theme = element_text(face = "italic")))+ 
  labs(x = "Percentage in smallest size class", y = "PCF minimum")+
  theme(axis.title.x = element_text(face = "bold"),    axis.title.y = element_text(face = "bold"))+
  labs(colour="Taxa",shape="Bedding Plane")
  
gga.reg.ch<-ggarrange(plot.iqr.ch,plot.PerS.ch, ncol=1,nrow=2, common.legend  = TRUE, legend="right")     


gga.reg.ch


####
# Find the PCFS 
####
##

pcf.StS.char<-envelope(ic.species.final$PopulationData_StS_Charnia.txt  ,pcf, nsim=999,nrank=50)
pcf.bb.cha<-envelope(ic.species.final$PopulationData_BB_Charniodiscus.txt  ,pcf, nsim=999,nrank=50)
pcf.bb.char<-envelope(ic.species.final$PopulationData_BB_Charnia.txt  ,pcf, nsim=999,nrank=50)
pcf.bb.primo<-envelope(ic.species.final$PopulationData_BB_Primocandelabrum.txt  ,pcf, nsim=999,nrank=50)
pcf.bc.fra<-envelope(ic.species.final$PopulationData_BC_Fractofusus.txt  ,pcf, nsim=999,nrank=50)
pcf.d.bra<-envelope(ic.species.final$PopulationData_D_Bradgatia.txt  ,pcf, nsim=999,nrank=50)
pcf.d.bra<-envelope(ic.species.final$PopulationData_D_Bradgatia.txt  ,pcf, nsim=999,nrank=50)
pcf.d.fra<-envelope(ic.species.final$PopulationData_D_Fractofusus.txt  ,pcf, nsim=999,nrank=50)
pcf.d.pect<-envelope(ic.species.final$PopulationData_D_Pectinfrons.txt  ,pcf, nsim=999,nrank=50)
pcf.e.beo<-envelope(ic.species.final$PopulationData_E_beothukis.txt,pcf, nsim=999,nrank=50)
pcf.e.bra<-envelope(ic.species.final$PopulationData_E_bradgatia.txt,pcf, nsim=999,nrank=50)
pcf.e.chaP<-envelope(ic.species.final$PopulationData_E_CharniodiscusP.txt,pcf, nsim=999,nrank=50)
pcf.e.chaS<-envelope(ic.species.final$PopulationData_E_CharniodiscusS.txt,pcf, nsim=999,nrank=50)
pcf.e.fra<-envelope(ic.species.final$PopulationData_E_Fractofusus.txt,pcf, nsim=999,nrank=50)
pcf.e.plum<-envelope(ic.species.final$PopulationData_E_Plum.txt,pcf, nsim=999,nrank=50)
pcf.e.primo<-envelope(ic.species.final$PopulationData_E_Primo.txt,pcf, nsim=999,nrank=50)
pcf.e.thect<-envelope(ic.species.final$ZPopulationData_E_Thectardis.txt,pcf, nsim=999,nrank=50)
pcf.e.thect<-envelope(ic.species.final$ZPopulationData_E_Thectardis.txt,pcf, nsim=999,nrank=50)
pcf.g.bra<-envelope(ic.species.final$PopulationData_G_Bradgatia.txt  ,pcf, nsim=999,nrank=50)
pcf.g.bra<-envelope(ic.species.final$PopulationData_G_Bradgatia.txt  ,pcf, nsim=999,nrank=50)
pcf.h14.fra<-envelope(ic.species.final$PopulationData_H14_Fractofusus.txt  ,pcf, nsim=999,nrank=50)
pcf.lmp.beo<-envelope(ic.species.final$PopulationData_LMP_Beothukis.txt,pcf, nsim=999,nrank=50)
pcf.lmp.culmo<-envelope(ic.species.final$PopulationData_LMP_Culmofrons.txt,pcf, nsim=999,nrank=50)
pcf.lmp.ost<-envelope(ic.species.final$PopulationData_LMP_OstrichFeather.txt,pcf, nsim=999,nrank=50)

#####
#Find the interspecific PCFS

inter.e.plum.chaP<-superimpose(plum=unmark(ic.species.final$PopulationData_E_Plum),chaP=unmark(ic.species.final$PopulationData_E_CharniodiscusP))
pcf.e.plum.chaP<-envelope(inter.e.plum.chaP,pcfcross, nsim=999,nrank=50)#,funargs=c(stoyan=0.8))

inter.e.primo.chaP<-superimpose(primo=unmark(ic.species.final$PopulationData_E_Plum),chaP=unmark(ic.species.final$PopulationData_E_CharniodiscusP))
pcf.e.primo.chaP<-envelope(inter.e.primo.chaP,pcfcross, nsim=999,nrank=50)
inter.e.plum.chaS<-superimpose(plum=unmark(ic.species.final$PopulationData_E_Plum),chaS=unmark(ic.species.final$PopulationData_E_CharniodiscusS))
pcf.e.plum.chaS<-envelope(inter.e.plum.chaS,pcfcross, nsim=999,nrank=50)
inter.e.primo.chaS<-superimpose(primo=unmark(ic.species.final$PopulationData_E_Plum),chaS=unmark(ic.species.final$PopulationData_E_CharniodiscusS))
pcf.e.primo.chaS<-envelope(inter.e.primo.chaS,pcfcross, nsim=999,nrank=50)

inter.e.fra.chaS<-superimpose(fra=unmark(ic.species.final$PopulationData_E_Fractofusus),chaS=unmark(ic.species.final$PopulationData_E_CharniodiscusS))
pcf.e.fra.chaS<-envelope(inter.e.fra.chaS,pcfcross, nsim=999,nrank=50)
inter.e.fra.chaP<-superimpose(fra=unmark(ic.species.final$PopulationData_E_Fractofusus),chaP=unmark(ic.species.final$PopulationData_E_CharniodiscusP))
pcf.bb.e.chaP<-envelope(inter.e.fra.chaP,pcfcross, nsim=999,nrank=50)


inter.bb.char.cha<-superimpose(char=unmark(ic.species.final$PopulationData_BB_Charnia),cha=unmark(ic.species.final$PopulationData_BB_Charniodiscus))
pcf.bb.char.cha<-envelope(inter.bb.char.cha,pcfcross, nsim=999,nrank=50)
inter.bb.primo.cha<-superimpose(char=unmark(ic.species.final$PopulationData_BB_Primocamdelabrum),cha=unmark(ic.species.final$PopulationData_BB_Charniodiscus))
pcf.bb.primo.cha<-envelope(inter.bb.primo.cha,pcfcross, nsim=999,nrank=50)
inter.bb.char.primo<-superimpose(char=unmark(ic.species.final$PopulationData_BB_Charnia),cha=unmark(ic.species.final$PopulationData_BB_Primocandelabrum))
pcf.bb.char.primo<-envelope(inter.bb.char.primo,pcfcross, nsim=999,nrank=50)

inter.culmo.ost<-superimpose(beo=unmark(ic.species.final$PopulationData_LMP_Culmofrons),ost=unmark(ic.species.final$PopulationData_LMP_OstrichFeather))
pcf.culmo.ost<-envelope(inter.culmo.ost,pcfcross, nsim=999,nrank=50)
inter.beo.ost<-superimpose(beo=unmark(ic.species.final$PopulationData_LMP_Beothukis),ost=unmark(ic.species.final$PopulationData_LMP_OstrichFeather))
pcf.beo.ost<-envelope(inter.beo.ost,pcfcross, nsim=999,nrank=50)

#Plot Interspecific PCFs and barplots for heteromyopia.
#################
df.e.primo.chaP <- data.primome(r=pcf.e.primo$r, e.primo=pcf.e.primo$obs,e.chaP=pcf.e.chaP$obs,e.primoChaP=pcf.e.primo.chaP$obs)

p1.pcfs<-ggplot(data=df.e.primo.chaP, aes(x=r, y=e.primo)) +
  geom_line(linetype = "dashed",linewidth=1.5) +
  geom_line(data=df.e.primo.chaP, aes(x=r, y=e.chaP),linewidth=1.5,linetype = "dotted",) +
  geom_line(data=df.e.primo.chaP, aes(x=r, y=e.primoChap),linewidth=1.5,linetype = "solid",) +
  theme_classic() +
  coord_cartesian(ylim = c(0.5, 2)) + 
  geom_hline(yintercept=1) +
  labs(x="Distance (m)", y = "PCF",title="E: Primo and ChaP")

p2<-plot_quantums(pcf.e.primo,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: primo P")
p3<-plot_quantums(pcf.e.chaP,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: ChaP")
p4<-plot_quantums(pcf.e.primo.chaP,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: primo and ChaP")

gga1<-ggarrange(p1.pcfs,p2,p3,p4, ncol=1,nrow=4,heights=c(2,0.4,0.5,0.6),align=c("v"))

##pcf.e.fra.chaP
df.e.fra.chaP <- data.frame(r=pcf.e.fra$r, e.fra=pcf.e.fra$obs,e.chaP=pcf.e.chaP$obs,e.fraChaP=pcf.e.fra.chaP$obs)

p1.pcfs<-ggplot(data=df.e.fra.chaP, aes(x=r, y=e.fra)) +
  geom_line(linetype = "dashed",linewidth=1.5) +
  geom_line(data=df.e.fra.chaP, aes(x=r, y=e.chaP),linewidth=1.5,linetype = "dotted",) +
  geom_line(data=df.e.fra.chaP, aes(x=r, y=e.fraChaP),linewidth=1.5,linetype = "solid",) +
  theme_classic() +
  coord_cartesian(ylim = c(0.5, 2)) + 
  geom_hline(yintercept=1) +
  labs(x="Distance (m)", y = "PCF",title="E: fra and ChaP")

p2<-plot_quantums(pcf.e.fra,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: fra ")
p3<-plot_quantums(pcf.e.chaP,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: ChaP")
p4<-plot_quantums(pcf.e.fra.chaP,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: fra and ChaP")

gga2<-ggarrange(p1.pcfs,p2,p3,p4, ncol=1,nrow=4,heights=c(2,0.4,0.5,0.6),align=c("v"))

##pcf.e.fra.chaS
df.e.fra.chaS <- data.frame(r=pcf.e.fra$r, e.fra=pcf.e.fra$obs,e.chaS=pcf.e.chaS$obs,e.fraChaP=pcf.e.fra.chaS$obs)

p1.pcfs<-ggplot(data=df.e.fra.chaS, aes(x=r, y=e.fra)) +
  geom_line(linetype = "dashed",linewidth=1.5) +
  geom_line(data=df.e.fra.chaS, aes(x=r, y=e.chaS),linewidth=1.5,linetype = "dotted",) +
  geom_line(data=df.e.fra.chaS, aes(x=r, y=e.fraChaP),linewidth=1.5,linetype = "solid",) +
  theme_classic() +
  coord_cartesian(ylim = c(0.5, 2)) + 
  geom_hline(yintercept=1) +
  labs(x="Distance (m)", y = "PCF",title="E: fra and ChaS")

p2<-plot_quantums(pcf.e.fra,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: fra ")
p3<-plot_quantums(pcf.e.chaS,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: ChaS")
p4<-plot_quantums(pcf.e.fra.chaS,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="E: fra and ChaS")

gga3<-ggarrange(p1.pcfs,p2,p3,p4, ncol=1,nrow=4,heights=c(2,0.4,0.5,0.6),align=c("v"))


##pcf.bb.char.cha
df.bb.char.cha <- data.frame(r=pcf.bb.char$r, bb.char=pcf.bb.char$obs,bb.cha=pcf.bb.cha$obs,bb.charCha=pcf.bb.char.cha$obs)

p1.pcfs<-ggplot(data=df.bb.char.cha, aes(x=r, y=bb.char)) +
  geom_line(linetype = "dashed",linewidth=1.5) +
  geom_line(data=df.bb.char.cha, aes(x=r, y=bb.cha),linewidth=1.5,linetype = "dotted",) +
  geom_line(data=df.bb.char.cha, aes(x=r, y=bb.charCha),linewidth=1.5,linetype = "solid",) +
  theme_classic() +
  coord_cartesian(ylim = c(0.5, 2)) + 
  geom_hline(yintercept=1) +
  labs(x="Distance (m)", y = "PCF",title="BB: Charnia and Charniodiscus")

p2<-plot_quantums(pcf.bb.cha,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="BB: Charniodiscus")
p3<-plot_quantums(pcf.bb.char,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="BB: Charnia ")
p4<-plot_quantums(pcf.bb.char.cha,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="BB: Charnia and Charniodiscus")

gga4<-ggarrange(p1.pcfs,p2,p3,p4, ncol=1,nrow=4,heights=c(2,0.4,0.5,0.6),align=c("v"))

##pcf.culmo.ost
df.lmp.culmo.ost <- data.frame(r=pcf.culmo.ost$r, lmp.culmo=pcf.lmp.culmo$obs,lmp.ost=pcf.lmp.ost$obs,lmp.culmo.ost=pcf.culmo.ost$obs)

p1.pcfs<-ggplot(data=df.lmp.culmo.ost, aes(x=r, y=lmp.culmo)) +
  geom_line(linetype = "dashed",linewidth=1.5) +
  geom_line(data=df.lmp.culmo.ost, aes(x=r, y=lmp.ost),linewidth=1.5,linetype = "dotted") +
  geom_line(data=df.lmp.culmo.ost, aes(x=r, y=lmp.culmo.ost),linewidth=1.5,linetype = "solid") +
  theme_classic() +
  coord_cartesian(ylim = c(0.5, 2)) + 
  geom_hline(yintercept=1) +
  labs(x="Distance (m)", y = "PCF",title="LMP: Culmo and Ost")

p2<-plot_quantums(pcf.lmp.culmo,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5) + labs(x="LMP Culmo")
p3<-plot_quantums(pcf.lmp.ost,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="LMP ostrich")
p4<-plot_quantums(pcf.culmo.ost,full_fun=FALSE,legend_position="none",color_scale = c("blue","grey","red"), base_size = 5)+ labs(x="LMP Culmo and Ostrich")

gga5<-ggarrange(p1.pcfs,p2,p3,p4, ncol=1,nrow=4,heights=c(2,0.4,0.5,0.6),align=c("v"))

ggarrange(gga1,gga2,gga3,gga4,gga5,nrow=1,ncol=5)

#####
####
#run ABC from Monte_Carlo_parameter_exploration_abc_final.Rmd
####
sim_param<- data.frame(nu=sim_res$nu, aid=sim_res$aid, wval=sim_res$wval, hval=sim_res$hval)
alpha_sim_mean <- colMeans(sim_res$alpha_sims, na.rm = TRUE)

sim_para_alpha<-cbind(sim_param,alpha_sim_mean)

sim_avalon<-sim_para_alpha[sim_para_alpha[,2]==5,]
sim_avalon<-sim_avalon[sim_avalon[,3]<0.1,]


#values=c("#0000FF", "#00FF00", "#FF0000")) 
 plot(density(avalon_rej$adj.values[,3]), main="Dispersal", xlab="alpha", ylab="Density",col="#0000FF",lwd=2)
lines(density(white_rej$adj.values[,3]),col="#00FF00",lwd=2)
lines(density(nama_rej$adj.values[,3]),col="#FF0000",lwd=2)

par(mfrow=c(3,1))

plot(density(avalon_rej$adj.values[,1]), main="Migration", xlab="alpha", ylab="Density",col="#0000FF",lwd=2)
lines(density(white_rej$adj.values[,1]),col="#00FF00",lwd=2)
lines(density(nama_rej$adj.values[,1]),col="#FF0000",lwd=2)

plot(density(avalon_rej$adj.values[,2]), main="Environmental heterogeneity", xlab="alpha", ylab="Density",col="#0000FF",lwd=2,ylim=c(0,1.0))#,xlim=c(4,8))
lines(density(white_rej$adj.values[,2]),col="#00FF00",lwd=2)
lines(density(nama_rej$adj.values[,2]),col="#FF0000",lwd=2)

plot(density(avalon_rej$adj.values[,4]), main="Niche seperation", xlab="alpha", ylab="Density",col="#0000FF",lwd=2)
lines(density(white_rej$adj.values[,4]),col="#00FF00",lwd=2)
lines(density(nama_rej$adj.values[,4]),col="#FF0000",lwd=2)

res3<-c(1:500)
data2<-c(avalon_rej$ss,white_rej$ss,nama_rej$ss)
data.names<-rbind(matrix("Avalon",length(res3),1),matrix("WhiteSea",length(res3),1),matrix("Nama",length(res3),1))


data.gg<-data.frame(data.names, data2,data2)

data.gg<-data.gg[data.gg[,2]!=0,]

#### violin plots

ggplot(data.gg, aes(x=data.names, y=data2),scale_fill_manual(values=c("#0000FF", "#00FF00", "#FF0000")))  +
 geom_violin(aes(fill= data.names),adjust=1.5)  + 
       scale_color_manual(values=c("#0000FF", "#00FF00", "#FF0000")) + 
       labs(title="Alpha Diversity", subtitle="",  x="Assemblage", y="Alpha Diversity")  +
       geom_boxplot(width=0.1, color="black", alpha=0.2)

##### extended data figure

# Plot PCFs

par(mfrow=c(1,4),mai=c(0.5,0.5,0.5,0.5))

plot(pcf.d.bra,main="D: Bradgatia ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.g.bra,main="G: Bradgatia ",ylim=c(0.25,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.test.thect,main="E:Thectardis ",ylim=c(0.25,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.StS.char,main="St Shotts: Charnia ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,4), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.e.primo,main="E: Primocandelabrum ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

###

###
par(mfrow=c(1,4),mai=c(0.5,0.5,0.5,0.5))
#top row

plot(pcf.e.primo,main="E: Primocandelabrum ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.e.fra,main="E: Fractofusus ",ylim=c(0.75,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.e.chaS,main="E:CharniodiscusS ",ylim=c(0.75,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.bb.char,main="BB: Charnia ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,4), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.lmp.culmo,main="LMP: Culmofrons ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

#middle row
plot(pcf.e.chaP,main="E:CharniodiscusP ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)
plot(pcf.e.chaP,main="E:CharniodiscusP ",ylim=c(0.75,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.e.fra,main="E: Fractofusus ",ylim=c(0.75,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.bb.cha,main="BB:Charniodiscus ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,4), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.lmp.ost,main="LMP: Ostrich Feathers ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

#bottom row

plot(pcf.e.primo.chaP,main="E: Primocandelabrum and CharniodiscusP ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.e.fra.chaP,main="E: Fractofusus and CharniodiscusP ",ylim=c(0.75,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.e.fra.chaS,main="E: Fractofusus and CharniodiscusS ",ylim=c(0.75,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.bb.char.cha,main="BB: Charnia and Charniodiscus ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,4), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.culmo.ost,main="LMP: Culmofrons and Ostrich Feathers ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

#intraspecific

plot(pcf.d.bra,main="D: Bradgatia ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.g.bra,main="G: Bradgatia ",ylim=c(0.25,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.test.thect,main="E:Thectardis ",ylim=c(0.25,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,3), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

plot(pcf.StS.char,main="St Shotts: Charnia ",ylim=c(0.5,2),lwd=3,legend=FALSE,xaxs="i",yaxs="i",xlab=substitute(paste(bold("Distance (m)"))),ylab=substitute(paste(bold("PCF"))), frame.plot = FALSE) #chaP primo1
axis(side = 1, lwd = 2,c(0,4), ann=FALSE)
axis(side = 2, lwd = 2,c(0.4,2), ann=FALSE)

##################################

#Example Isotropy figures

#generate TC examples
ppp.tc.eg<-(rThomas(15,0.025,10))
ppp.tc.eg.stretch<-ppp(ppp.tc.eg$x*3,ppp.tc.eg$y)
ppp.tc.eg.stretch1<-ppp(ppp.tc.eg$x*2,ppp.tc.eg$y)

#Modern data 
modern.data<-list()
data.input.fn2<-list.files("DataModern")

for(i in 1:length(data.input.fn2)) 
{
	modern.data[[i]]<-read.delim(paste("DataModern/",data.input.fn2[i],sep="")) 
}


mod.species.final<-list()
for(i in 1:3)
{
	plot(modern.data[[i]][,1:2])
	win.mod<-clickpoly(add=TRUE) #give outline
	mod.species.final[[i]]<-ppp(modern.data[[i]][,1],modern.data[[i]][,2],window=win.mod)
}





#generate the thomas clusters and plot htems.

par(mfrow=c(3,3))
plot(ppp.tc.eg,cex=0.7,main="")
plot(ppp.tc.eg.stretch1,clipwin=square(1),cex=0.7,main="")
plot(ppp.tc.eg.stretch,clipwin=square(1),cex=0.7,main="")
rose(pairorient(ppp.tc.eg,0,0.10,sigma=20),unit="degree",col="purple",main="")#note range is different due to different unit and spatial scales of clustering because they are small.
rose(pairorient(ppp.tc.eg.stretch1,0,0.10,sigma=20),unit="degree",col="purple",main="")#note range is different due to different unit and spatial scales of clustering because they are small.
rose(pairorient(ppp.tc.eg.stretch,0,0.10,sigma=20),unit="degree",col="purple",main="")#note range is different due to different unit and spatial scales of clustering because they are small.

rose(pairorient(mod.species.final[[1]],0,10,sigma=20),unit="degree",col="purple", main="Hydroid colony")#note range is different due to different unit and spatial scales of clustering because they are small.
rose(pairorient(mod.species.final[[2]],0,0.2,sigma=20),unit="degree",col="blue", main="Deep sea community: Slope")
rose(pairorient(mod.species.final[[3]],0,0.2,sigma=20),unit="degree",col="blue", main="Deep sea community: Ridge")

#to get the IQR for the modern/simiulated data.

po.mod<-list()

po.mod[[1]]<-pairorient(ppp.tc.eg,0,0.10,sigma=20)
po.mod[[2]]<-pairorient(ppp.tc.eg.stretch1,0,0.10,sigma=20)
po.mod[[3]]<-pairorient(ppp.tc.eg.stretch,0,0.10,sigma=20)

po.mod[[4]]<-pairorient(mod.species.final[[1]],0,0.2,sigma=20)
po.mod[[5]]<-pairorient(mod.species.final[[2]],0,0.2,sigma=20)
po.mod[[6]]<-pairorient(mod.species.final[[3]],0,10,sigma=20)

IQR.mod<-c(1:6)

for(i in 1:6)
{
	IQR.mod[i]<-summary(po.mod[[i]]$border)[5]-summary(po.mod[[i]]$border)[2]
}