# 【自创】用户频繁投资模式的挖掘
【项目时间】：2017/08/22 - 2017/08/31
【项目目标】：挖掘用户多个投资月间的频繁投资模式（日期、金额）。
【项目难点】：①定义什么是频繁；②识别频繁的模式（假设检验的统计模型构造）
【项目实现】：
## 一、频繁模式的定义：
多个连续月度间具有相似的投资时间、金额，且每月在该段时间的投资总额占当月总投资额相对显著的比例。
总结起来满足以下三种特征：①时间集中；②金额集中；③金额稳定。

## 二、模式识别：
### 1、划分时间颗粒度。
将一个月的频繁时间段设定为5天。即在记录内寻找用户是否在各个月的某连续5天中具备频繁投资模式。
### 2、寻找时间集中模式。
#### 2.1 前提：
认为用户只要在某5日区间内投资，就认为用户偏好这5日区间。
H0假设：用户无偏，对所有日期的偏好一视同仁，则对每个5日区间，用户偏好的概率为：$5/30=1/6$
H1假设：用户对某5日区间具有偏好。
则对每个自然月都可认为是一次独立试验，某5日区间成为偏好区间次数的分布满足二项分布$B(n=N，p=1/6)$，其中N为用户投资行为研究区间的自然月。
则进行二项分布检验（单侧greater检验）即可判断这5日区间是否满足时间集中特征。
>【关于时间补齐与权重衰减】
* *关于时间的补齐*
这里曾存在一些争议，但是仔细研究发现，需要对用户未发生投资的月份进行补齐。原因是如果用户长期没有发生投资，寻找其频繁模式是没有什么可信度的。但是就算补齐月份也要考虑到某些月份的特殊性，如1、2、10月这些涉及春节、国庆长假的月份，会很大程度上干扰对用户时间集中度的分析，因此在补齐的同时还要去掉这些月份的记录，不做分析。
* *关于权重的设置*
主要考虑到用户近期的表现才是最有说服力的=>就算之前用户表现得如何混乱，但只要最近三个月表现得十分有规律，也能识别出来。因此需要对每个月份（补齐后的）加上衰减因子。这样每次独立试验成功后不一定只算一次（近期的会大于1，远期的会小于1）
* *关于因子的选择*
考虑使用指数衰减因子。即$q^i$其中 i = 0,1,2,3，……N 形式。
关于q的大小选择：就是基于权重设置的初衷，希望在最差情况下也能保证在最近连续三个月成功也能识别出来。
由于试验次数N越小，在相同置信度下需要达到的成功比例越大。
认为最小试验次数为5，若置信度为0.95，有单侧greater检验:
`qbinom(0.05, size=5, prob=1/6, lower.tail=F)+1 = 3 `
 （成功次数大于等于3，才能在0.95置信度下推翻B(5,1/6)的H0假设），即成功比例至少要达到$3/5 = 0.6$.
 计算推导方法如下：
$\forall N$有：          $\sum_{i=0}^{2}q^i/\sum_{i=0}^{N-1}q^i>=0.6$
即：$\frac{1-q^3}{1-q}/\frac{1-q^N}{1-q}>=0.6$ 
继续推导有：$0.6q^N>=q^3-0.4$
若使此式恒成立，则有：$q^3<=0.4$
则：$q<=0.7368$

#### 2.2 用户时间补齐：
```r
# 创建连续月份日期的函数
# 连续月份格式为YYYYMM
seq.month<-function(from,to,yearSpan=c(2015,2016,2017),monthExcept=c(1,2,10)){
  m = 1:12%>%.[which(!.%in%monthExcept)]
  monthSeq = do.call(`+`,expand.grid(yearSpan*100,m))%>%.[which(.>=from&.<=to)]%>%sort(.)
  return(monthSeq)
}

# 用户月份时间补齐并加权重的方法
user_invest_summary = invest_month_summary[userid==user,]%>%
    .[CJ(month=seq.month(from = min(month),
					     to=max(month),
					     yearSpan = yearSpan,
					     monthExcept=c(2,10))),
	  on="month"]%>%
    .[,total_amount:=replace(total_amount,is.na(total_amount),0)]%>%
    .[,r:=alpha^rev(.I-1)]
```

#### 2.3 时间集中模式的检验
创建连续的长度为5的时间片段如：[1,5]，[2,6]，[3,7]等。
对于每个区间分别进行H0假设为：$B(n=N，p=1/6)$的二项检验。
```r
# 创建时间片段，用起始日作为标记。不必连续创建1-30，只需要创建能覆盖用户最小和最大日期之间的连续日期即可。
minDay = min(user_invest_log$day) 
maxDay = max(user_invest_log$day)
timeLineStart = minDay:pmax(minDay,maxDay-daySpan+1)

# 检验函数，得到关于该时间片段集中度的可信度
# x为时间片段的起始日期
# r为独立试验的权重向量
# N为独立实验的次数
# prob = p = 1/6
months = user_invest_summary$month
N = length(months)
rseq = user_invest_summary$r
r = rseq*N/sum(rseq)
f1<-function(x,df,months,r,N,prob=p){
  y = df[between(day,x,x+4),]$month%>%unique(.)%>%sort(.)
  # 计算试验成功的次数（计算包含了权重）
  judge = sum((months%in%y)*r)
  return(pbinom(floor(judge)-1,N,prob = prob,lower.tail = F))
}

# 在使用时，采用高效的apply方法：
timeFocusJudge = mapply(FUN = f1,timeLineStart,MoreArgs = list(df=user_invest_log,
                                                                 months,
                                                                 r=r,
                                                                 N=N,
                                                                 prob=p))
# 根据项目设定的可信度阈值，筛选有效的时间片段
validTimeLineStart = timeLineStart[timeFocusJudge<=(1-conf.level)]
```
### ３、寻找金额集中模式。
#### 3.1 定义
金额的集中指的是在该月内，用户将其占月总投资额显著比例的钱投在了某时间区间内。
难点在于对显著性的检验。
#### 3.2 方法
将每个月都设定为具有30次独立试验的事件，每次试验承载的金额为`月总投资额/30`。则对于任意一个时间区间内的时间发生的次数为：`时间段内的投资金额/(月总投资额/30)`，也就是`30*时间段内的投资额/月总投资额`。
H0假设：事件的发生时间是均匀分布的，即在某一特定时间区间内的发生次数满足二项分布$B(30, 1/6)$
H1假设：事件的发生时间是不均匀的（用户是有偏好的）。
则对每个月进行二项分布检验（单侧greater），可得到每个月在该时间段发生金额集中的可信度。
根据各个月的可信度及月度权重，可得到综合可信度分数。
**难点在于对综合可信度分数的检验**，因为用户各个月的表现可能不同，那要达到多少才能认为用户确实在这个区间金额集中呢？

根据理论：针对简单H0假设检验而计算的p值满足[0,1]上的均匀分布。
则每个月得到的可信度满足[0, 1]上的均匀分布：即$conf\sim U(0,1)$，有$E = 0.5$和$Var = \frac{(1-0)^2}{12}$

再根据中心极限定理，可信度的累加可视为满足正态分布，即$\sum_{i}conf \sim Norm(E*N,\sqrt{N*Var})$
>注意：虽然要满足中心极限定理，需要N很大，但是这里的检验不妨碍。

对综合可信度进行假设检验：
H0假设：可信度的分布满足均匀分布；
H1假设：可信度的分布不满足均匀分布。

#### 3.3 金额集中模式的检验
```r
# x：时间片段起始日期
# trialsNum = 30
# mean = 30*1/6 = 5
# sd = sqrt(30 * (1-1/6) * 1/6)
focusLog = df[between(day,x,x+4),][,.(amount=sum(invest_amount)),by=month]%>%
		    .[dfMonthSummary[,c("month","total_amount")],on="month"]%>%
		    .[,amount:=replace(amount,is.na(amount),0)]%>%
		    .[,conf:=round(pnorm(amount/(total_amount+0.01)*trialsNum,mean,sd)*10000)/10000]
judge = sum(focusLog$conf*r)
# 关于金额的时间集中度的可信度
concentrateConf = round(pnorm(judge,mean=0.5*N,sd=sqrt(N*1/12))*100,2)
```

### 4、寻找金额稳定性。
对每月金额集中度显著的月份进行金额稳定性的评价。
常见的稳定性评价指标有：标准差、方差、极差、分位距、标准差率等。`这里使用的是标准差率，即标准差/平均数`。
并对这一值进行打分，`标准差率=0时，为满分；标准差率 = 0.1时，为60分`。
采用Logistic式打分曲线进行拟合，得到打分公式：
$y = \frac{120}{1+e^{8.047(x-0.2)}}$

```r
# 包含金额集中度和金额稳定性评价的函数
f2<-function(x,df,dfMonthSummary,r,N,trialsNum,mean,sd,conf.level){
  focusLog = df[between(day,x,x+4),][,.(amount=sum(invest_amount)),by=month]%>%
    .[dfMonthSummary[,c("month","total_amount")],on="month"]%>%
    .[,amount:=replace(amount,is.na(amount),0)]%>%
    .[,conf:=round(pnorm(amount/(total_amount+0.01)*trialsNum,mean,sd)*10000)/10000]
  judge = sum(focusLog$conf*r)
  # 关于金额的时间集中度的可信度
  concentrateConf = round(pnorm(judge,mean=0.5*N,sd=sqrt(N*1/12))*100,2)
  # 金额稳定的评价指数,标尺为标准正态分布的分位距qnorm(0.9)-qnorm(0.1)=2.563103，定为60分
  selectAmount = focusLog[conf>=conf.level,]$amount
  if(length(selectAmount)<3){
    meanAmount = 0
    stabledConf =0
  }else{
    meanAmount = median(selectAmount)
    stabledConf = {
      y = sd(selectAmount)/mean(selectAmount)
      round(120/(1+exp(8.047*(y-0.2))),2)
    }
  }
  return(data.table(start=x,concentrateConf,meanAmount,stabledConf))
}

# 采用高效apply方法进行检验
tmp<-mapply(FUN = f2,validTimeLineStart,MoreArgs = list(df=user_invest_log,
                                                          dfMonthSummary = user_invest_summary,
                                                          r=r,
                                                          N=N,
                                                          trialsNum = trialsInMonth,
                                                          mean=meanSuccess,
                                                          sd=sdSuccess,
                                                          conf.level = conf.level))%>%
    t(.)%>%
    apply(.,2,function(x) sapply(x,unclass))%>%
    as.data.table(.)%>%
    .[,totalScore:=stabledConf+concentrateConf]%>%
    .[stabledConf>=70&concentrateConf>=85,]
```
