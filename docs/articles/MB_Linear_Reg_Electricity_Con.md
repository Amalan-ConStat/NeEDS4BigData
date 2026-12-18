# Model based Subsampling for Electric Consumption Data

``` r

# Load the R packages
library(NeEDS4BigData)
library(ggplot2)
library(ggpubr)
library(kableExtra)
library(tidyr)
library(psych)
library(gam)

# Theme for plots
Theme_special<-function(){
  theme(legend.key.width= unit(1,"cm"),
        axis.text.x= element_text(color= "black", size= 12, angle= 30, hjust=0.75),
        axis.text.y= element_text(color= "black", size= 12), 
        strip.text= element_text(colour= "black", size= 12, face= "bold"),
        panel.grid.minor.x= element_blank(),
        axis.title= element_text(color= "black", face= "bold", size= 12),
        legend.text= element_text(color= "black", size= 11),
        legend.position= "bottom",
        legend.margin= margin(0,0,0,0),
        legend.box.margin= margin(-1,-2,-1,-2)) 
}
```

## Understanding the electric consumption data

\`\`Electric power consumption’’ data (Hebrail and Berard 2012), which
contains $`2,049,280`$ measurements for a house located at Sceaux,
France between December 2006 and November 2010. The data contains $`4`$
columns, the first column is the response variable and the rest are
covariates, however we only use the first $`25\%`$ of the data for this
demonstration. The response $`y`$ is the log scaled intensity, while the
covariates are active electrical energy in the a) voltage ($`X_1`$), b)
kitchen ($`X_2`$), b) laundry room ($`X_3`$) and d) water-heater and
air-conditioner ($`X_4`$). The covariates are scaled to be mean of zero
and variance of one. For the given data subsampling methods are
implemented assuming the main effects model can describe the data.

``` r

# Selecting 25% of the big data and prepare it
indexes<-1:ceiling(nrow(Electric_consumption)*0.25)
Original_Data<-cbind(Electric_consumption[indexes,1],1,Electric_consumption[indexes,-1])
colnames(Original_Data)<-c("Y",paste0("X",0:ncol(Original_Data[,-c(1,2)])))

# Scaling the covariate data
for (j in 3:6) {
  Original_Data[,j]<-scale(Original_Data[,j])
}

head(Electric_consumption) %>% 
  kable(format = "html",
        caption = "First few observations of the electric consumption data.")
```

| Intensity | Voltage | EE_Kitchen | EE_Laundry | EE_WH_AC |
|----------:|--------:|-----------:|-----------:|---------:|
|  2.912351 |  234.84 |          0 |          1 |       17 |
|  3.135494 |  233.63 |          0 |          1 |       16 |
|  3.135494 |  233.29 |          0 |          2 |       17 |
|  3.135494 |  233.74 |          0 |          1 |       17 |
|  2.760010 |  235.68 |          0 |          1 |       17 |
|  2.708050 |  235.02 |          0 |          2 |       17 |

First few observations of the electric consumption data. {.table}

``` r

# Setting the sample sizes
N<-nrow(Original_Data); M<-250; k<-seq(8,20,by=2)*100; rep_k<-rep(k,each=M)
```

Based on this model the methods random sampling, leverage sampling (Ma
et al. 2014; Ma and Sun 2015), $`A`$-optimality subsampling with
Gaussian Linear Model (Lee et al. 2022), $`A`$- and $`L`$-optimality
subsampling (Ai et al. 2021; Yao and Wang 2021) and $`A`$-optimality
subsampling with response constraint (Zhang et al. 2021) are implemented
on the big data.

``` r

# define colours, shapes, line types for the methods
Method_Names<-c("A-Optimality","L-Optimality","A-Optimality GauLM","A-Optimality MC",
                "Shrinkage Leverage","Basic Leverage","Unweighted Leverage",
                "Random Sampling")
Method_Colour<-c("#BBFFBB","#50FF50","#00BB00","#008600",
                 "#F76D5E","#D82632","#A50021","#000000")
Method_Shape_Types<-c(rep(17,4),rep(4,3),16)
```

The obtained samples and their respective model parameter estimates are
over $`M=250`$ simulations across different sample sizes
$`k=r_f=(800,\ldots,2000)`$. We set the initial sample size of
$`r_0=400`$ for the methods that requires a random sample. From the
final samples, model parameters of the assume model are estimated. These
estimated model parameters are compared with the estimated model
parameters of the full big data through the mean squared error
$`MSE(\tilde{\beta}_k,\hat{\beta})=\frac{1}{MJ}\sum_{i=1}^M \sum_{j=1}^J(\tilde{\beta}_{k,j} - \hat{\beta}_j)^2`$.
Here, $`\tilde{\beta}_k`$ is the estimated model parameters from the
sample of size $`k`$ and $`\hat{\beta}`$ is the estimated model
parameters from the full big data, while $`j`$ is index of the model
parameter.

### Random sampling

Below is the code for this implementation.

``` r

# Random sampling
Final_Beta_RS<-matrix(nrow = length(k)*M,ncol = ncol(Original_Data[,-1])+1)
for (i in 1:length(rep_k)) {
  Temp_Data<-Original_Data[sample(1:N,rep_k[i]),]
  lm(Y~.-1,data=Temp_Data)->Results
  Final_Beta_RS[i,]<-c(rep_k[i],coefficients(Results))
  if(i==length(rep_k)){print("All simulations completed for random sampling")}
}
```

    ## [1] "All simulations completed for random sampling"

``` r

Final_Beta_RS<-cbind.data.frame("Random Sampling",Final_Beta_RS)
colnames(Final_Beta_RS)<-c("Method","Sample",paste0("Beta",0:4))
```

### Leverage sampling

``` r

# Leverage sampling
## we set the shrinkage value of S_alpha=0.9
NeEDS4BigData::LeverageSampling(rf=rep_k,Y=as.matrix(Original_Data[,1]),
                                X=as.matrix(Original_Data[,-1]),N=N,
                                S_alpha = 0.9,family = "linear")->Results
```

    ## Basic and shrinkage leverage probabilities calculated.

    ## Sampling completed.

``` r

Final_Beta_LS<-Results$Beta_Estimates
colnames(Final_Beta_LS)<-c("Method","Sample",paste0("Beta",0:4))
```

### A-optimality subsampling for Gaussian Linear Model

``` r

# A-optimality subsampling for Gaussian Linear Model
NeEDS4BigData::AoptimalGauLMSub(r0=400,rf=rep_k,
                                Y=as.matrix(Original_Data[,1]),
                                X=as.matrix(Original_Data[,-1]),N=N)->Results
```

    ## Step 1 of the algorithm completed.

    ## Step 2 of the algorithm completed.

``` r

Final_Beta_AoptGauLM<-Results$Beta_Estimates
Final_Beta_AoptGauLM$Method<-rep("A-Optimality GauLM",nrow(Final_Beta_AoptGauLM))
colnames(Final_Beta_AoptGauLM)<-c("Method","Sample",paste0("Beta",0:4))
```

### A- and L-optimality subsampling

``` r

# A- and L-optimality subsampling for GLM
NeEDS4BigData::ALoptimalGLMSub(r0=400,rf=rep_k,
                               Y=as.matrix(Original_Data[,1]),
                               X=as.matrix(Original_Data[,-1]),
                               N=N,family = "linear")->Results
```

    ## Step 1 of the algorithm completed.

    ## Step 2 of the algorithm completed.

``` r

Final_Beta_ALoptGLM<-Results$Beta_Estimates
colnames(Final_Beta_ALoptGLM)<-c("Method","Sample",paste0("Beta",0:4))
```

### A-optimality subsampling with measurement constraints

``` r

# A-optimality subsampling for without response
NeEDS4BigData::AoptimalMCGLMSub(r0=400,rf=rep_k,
                                Y=as.matrix(Original_Data[,1]),
                                X=as.matrix(Original_Data[,-1]),
                                N=N,family="linear")->Results
```

    ## Step 1 of the algorithm completed.

    ## Step 2 of the algorithm completed.

``` r

Final_Beta_AoptMCGLM<-Results$Beta_Estimates
Final_Beta_AoptMCGLM$Method<-rep("A-Optimality MC",nrow(Final_Beta_AoptMCGLM))
colnames(Final_Beta_AoptMCGLM)<-c("Method","Sample",paste0("Beta",0:4))
```

### Summary

``` r

# Summarising Results of Scenario one
Final_Beta<-rbind(Final_Beta_RS,Final_Beta_LS,
                  Final_Beta_AoptGauLM,Final_Beta_ALoptGLM,
                  Final_Beta_AoptMCGLM)

# Obtaining the model parameter estimates for the full big data model
lm(Y~.-1,data = Original_Data)->All_Results
coefficients(All_Results)->All_Beta
matrix(rep(All_Beta,by=nrow(Final_Beta)),nrow = nrow(Final_Beta),
       ncol = ncol(Final_Beta[,-c(1,2)]),byrow = TRUE)->All_Beta

remove(Final_Beta_RS,Final_Beta_LS,Final_Beta_AoptGauLM,Final_Beta_ALoptGLM,
       Final_Beta_AoptMCGLM,Temp_Data,Results,All_Results)
```

The mean squared error is plotted below.

``` r

# Obtain the mean squared error for the model parameter estimates
MSE_Beta<-data.frame("Method"=Final_Beta$Method,
                     "Sample"=Final_Beta$Sample,
                     "SE"=rowSums((All_Beta - Final_Beta[,-c(1,2)])^2)) 

MSE_Beta$Method<-factor(MSE_Beta$Method,levels = Method_Names,labels = Method_Names)

Mean_Data <- MSE_Beta |>
    group_by(Method,Sample) |>
    dplyr::summarise(Mean = mean(SE),
                     min=quantile(SE,0.05),
                     max=quantile(SE,0.95), .groups = "drop")

# Plot for the mean squared error with all methods
ggplot(data=Mean_Data,aes(x=factor(Sample),y=Mean,color=Method,shape=Method))+
  xlab("Sample Size")+ylab("Squared Error")+
  geom_point(size=3,position = position_dodge(width = 0.5))+
  geom_line(data=Mean_Data,aes(x=factor(Sample),y=Mean,group=Method,color=Method),
            position = position_dodge(width = 0.5))+
  geom_errorbar(data=Mean_Data,aes(ymin=min,ymax=max),
                width=0.3,position = position_dodge(width = 0.5))+
  scale_color_manual(values = Method_Colour)+
  scale_shape_manual(values = Method_Shape_Types)+
  theme_bw()+Theme_special()+
  guides(colour = guide_legend(nrow = 3))->p1

# Plot for the mean squared error with all methods except unweighted leverage
ggplot(data=Mean_Data[Mean_Data$Method != "Unweighted Leverage",],
       aes(x=factor(Sample),y=Mean,color=Method,shape=Method))+
  xlab("Sample Size")+ylab("Squared Error")+
  geom_point(size=3,position = position_dodge(width = 0.5))+
  geom_line(data=Mean_Data[Mean_Data$Method != "Unweighted Leverage",],
            aes(x=factor(Sample),y=Mean,group=Method,color=Method),
            position = position_dodge(width = 0.5))+
  geom_errorbar(data=Mean_Data[Mean_Data$Method != "Unweighted Leverage",],
                aes(ymin=min,ymax=max),width=0.3,
                position = position_dodge(width = 0.5))+
  scale_color_manual(values = Method_Colour[-7])+
  scale_shape_manual(values = Method_Shape_Types[-7])+
  theme_bw()+Theme_special()+
  guides(colour = guide_legend(nrow = 3))->p2

ggarrange(p1,p2,nrow = 2,ncol = 1,labels = "auto")
```

![Mean squared error for a) all the subsampling methods and b) without
unweighted leverage sampling, with 5% and 95% percentile
intervals.](MB_Linear_Reg_Electricity_Con_files/figure-html/Model%20parameter%20estimates-1.png)

Mean squared error for a) all the subsampling methods and b) without
unweighted leverage sampling, with 5% and 95% percentile intervals.

### References

Ai, Mingyao, Jun Yu, Huiming Zhang, and HaiYing Wang. 2021. “Optimal
Subsampling Algorithms for Big Data Regressions.” *Statistica Sinica* 31
(2): 749–72.

Hebrail, G, and A Berard. 2012. “Individual Household Electric Power
Consumption.” *UCI Machine Learning Repository*.

Lee, JooChul, Elizabeth D Schifano, and HaiYing Wang. 2022.
“Sampling-Based Gaussian Mixture Regression for Big Data.” *Journal of
Data Science* 21 (1): 158–72. <https://doi.org/10.6339/22-JDS1057>.

Ma, Ping, Michael Mahoney, and Bin Yu. 2014. “A Statistical Perspective
on Algorithmic Leveraging.” *International Conference on Machine
Learning*, 91–99.

Ma, Ping, and Xiaoxiao Sun. 2015. “Leveraging for Big Data Regression.”
*Wiley Interdisciplinary Reviews: Computational Statistics* 7 (1):
70–76.

Yao, Yaqiong, and HaiYing Wang. 2021. “A Review on Optimal Subsampling
Methods for Massive Datasets.” *Journal of Data Science* 19 (1): 151–72.

Zhang, Tao, Yang Ning, and David Ruppert. 2021. “Optimal Sampling for
Generalized Linear Models Under Measurement Constraints.” *Journal of
Computational and Graphical Statistics* 30 (1): 106–14.
