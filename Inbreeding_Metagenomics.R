# eggNOG and mpa - inbreeding + relatedness on the gut microbiome
# run inbreeding draft first so all libraries are loaded. 

#FROH_Telomeres <- read_csv("Output/FROH_Telomeres.csv")
FROH_intergen <- read_csv("Output/FROH_intergen.csv") %>% mutate(EPP = case_when(samefather %in% c("same","missing") ~ "WPP", samefather %in% "different" ~ "EPP"))
# eggNOG ----
NOGpf <- read_rds("InputTables/NOGpf.rds")
NOGpfsampledata <- data.frame(sample_data(NOGpf)) %>% rownames_to_column("Rownames")
NOGpffroh <- merge(NOGpfsampledata,FROH_intergen, by="BirdID",all.x=T) %>% column_to_rownames("Rownames")

ggplot(NOGpffroh, aes(CL_LargeFROH)) + geom_histogram()

NOGpfroh <- phyloseq(tax_table(NOGpf),otu_table(NOGpf),sample_data(NOGpffroh)) %>% filter_sample_data(Coverage > 0.1 & !is.na(CL_LargeFROH)) %>%
  mutate_sample_data(SexEstimate=as.factor(SexEstimate))

#write_rds(NOGpfroh, "InputTables/NOGpfroh.rds")
NOGpfroh <- readRDS("InputTables/NOGpfroh.rds")

# genomic nog alpha
NOGrarefyfroh <- rarefy_even_depth(NOGpfroh, rngseed=88,sample.size = 100000, replace=F)
# 
NOGrarefyfrohalpha <- alpha_estimate(NOGrarefyfroh) %>% mutate(Observed_scaled =exp(arm::rescale(Observed)) )

NOGrarefyfrohalpha %>% arrange(survive) %>% distinct(BirdID,.keep_all = T) %>% group_by(survive) %>% summarise(n=n())
# 
# n_distinct(NOGrarefyfrohalpha$BirdID)
# 
# nogobsfroh <- lmer(exp(arm::rescale(Observed)) ~ CL_LargeFROH +SamplingAge2  + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled  + SampleYear+ (1|BirdID), data=NOGrarefyfrohalpha)
# summary(nogobsfroh)
# vif(nogobsfroh)
# simulateResiduals(nogobsfroh,plot=T)
# r.squaredGLMM(nogobsfroh)
# tbl_regression(nogobsfroh, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
#   modify_column_hide(column = conf.low) %>%
#   modify_column_unhide(column = c(std.error,df,statistic)) %>%
#   add_glance_table(include = nobs) 
# 
# nogshanfroh <- lmer(exp(Shannon) ~ CL_LargeFROH +SamplingAge2  + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled  + SampleYear+ (1|BirdID), data=NOGrarefyfrohalpha)
# summary(nogshanfroh)
# vif(nogshanfroh)
# simulateResiduals(nogshanfroh,plot=T)
# r.squaredGLMM(nogshanfroh)
# tbl_regression(nogshanfroh, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
#   modify_column_hide(column = conf.low) %>%
#   modify_column_unhide(column = c(std.error,df,statistic)) %>%
#   add_glance_table(include = nobs) 
# 
# 
# # genomic nog beta
# NOGfrohclass <- aggregate_taxa(NOGpfroh,"Class")
# plot_composition(NOGfrohclass)
# 
# NOGfrohrare <- transform(NOGpfroh,"compositional") %>% core_members(., detection = 0.00001, prevalence = 0.05)
# NOGfrohCLR <- prune_taxa(NOGfrohrare,NOGpfroh) %>% transform(.,"clr") %>% filter_sample_data(!is.na(CL_LargeFROH))
# 
# NOGfrohCLRord <- ordinate(NOGfrohCLR, method="RDA",distance = "euclidean")
# 
# plot_ordination(NOGfrohCLR,NOGfrohCLRord, color="CL_LargeFROH") + scale_color_gradientn(colors=c("blue","red","green"))
# 
# NOGfrohCLRmat <-vegan_otu(NOGfrohCLR)
# NOGfrohCLR_st <- as(sample_data(NOGfrohCLR),"data.frame") %>% 
#   mutate(survive = as.factor(survive)) %>% group_by(BirdID) %>%
#   mutate(deltaAge = capage - mean(capage), meanAge = mean(capage),TerminalYearbird = case_when(any(TerminalYear %in% "1") ~ "1", TRUE ~ "0")) %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH,capage)
# n_distinct(NOGfrohCLR_st$BirdID)
# 
# permfroh <- how(nperm = 9999, blocks = NOGfrohCLR_st$BirdID)
# set.seed(888)
# NOGfrohCLRperm<- adonis2(NOGfrohCLRmat ~ CL_LargeFROH + capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled , data=NOGfrohCLR_st, permutations = permfroh, method = "euclidean", by= "margin")
# NOGfrohCLRperm
# 
# NOGfrohCLRperm2 <- adonis2(NOGfrohCLRmat ~ CL_LargeFROH + I(CL_LargeFROH^2) + SamplingAge + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled , data=NOGfrohCLR_st, permutations = permfroh, method = "euclidean", by= "margin")
# NOGfrohCLRperm2
# 
# # NOG aldex2 ----
# NOGfrohcore <- transform(NOGpfroh,"compositional") %>% core_members(., detection = 0.001, prevalence = 0.5)
# NOGfroh_no <- prune_taxa(NOGfrohcore,NOGpfroh) %>% filter_sample_data(!is.na(CL_LargeFROH))
# 
# # aldex2
# eggNOG_Cat_description <- read_csv("../HostGenetics/InputTables/eggNOG_Cat_description.csv")
# Chuen_new_COG_tax <- read.csv("~/Downloads/cog_all_results.tsv",sep="\t") %>% distinct(COG,.keep_all = T)
# NOGfroh_nocoremat <- round(data.frame(otu_table(NOGfroh_no)))
# NOGfroh_nocorest <- data.frame(sample_data(NOGfroh_no))
# mmNOG <- model.matrix(~  CL_LargeFROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled, NOGfroh_nocorest) 
# x.aldexNOG <- ALDEx2::aldex(NOGfroh_nocoremat, mmNOG, mc.samples=200, test="glm", effect=TRUE, include.sample.summary=FALSE, denom="all", verbose=FALSE, paired.test=FALSE, gamma=NULL)
# 
# x.aldexNOGfroh <- x.aldexNOG %>% dplyr::select(contains("FROH")) %>% rownames_to_column("OTU") %>% rename(pval = CL_LargeFROH.pval,) %>% mutate(direct = case_when(CL_LargeFROH.Est < 0 & pval < 0.05 ~ "Negative_LFC", CL_LargeFROH.Est > 0 & pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),cog = case_when(pval < 0.05 ~ OTU)) %>% mutate(taxonsig = case_when(pval < 0.1 ~ OTU)) %>% merge(.,Chuen_new_COG_tax,by.x="cog",by.y="COG",all.x=T ) 
# 
# frohnogaldexplot  <- ggplot(x.aldexNOGfroh, aes(x= CL_LargeFROH.Est,y=  -log(pval),color=direct, label=cog)) +
#   geom_point(size =3) +
#   geom_text_repel(size=3, colour="black") +
#   ggtitle("")+
#   xlab("Log fold change FROH") +
#   ylab("-log(p-value)")+
#   scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
#   theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))
# 

# intergenerational nog ----

# inter nog alpha ----
nogobsfroh_int <- lmer(Observed_scaled ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + EPP +SamplingAge2  + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled  + SampleYear + (1|BirdID)  + (1|MotherID) + (1|FatherID) + (1|SocialFather), data=NOGrarefyfrohalpha)
summary(nogobsfroh_int)
simulateResiduals(nogobsfroh_int,plot=T)
vif(nogobsfroh_int)
tbl_regression(nogobsfroh_int, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
  modify_column_hide(column = conf.low) %>%
  modify_column_unhide(column = c(std.error,df,statistic)) %>%
  add_glance_table(include = nobs) 
r.squaredGLMM(nogobsfroh_int)
nogobsfroh_intdata <- ggpredict(nogobsfroh_int, terms=c("Father_FROH [all]"))
nogobsfroh_intdataplot <- plot(nogobsfroh_intdata,show_data=T) + 
  labs(x="Genetic father inbreeding coefficient", y="Transformed metagenomic functional richness", title = "") +
  theme_tufte(base_size = 15, base_family = "Arial")+ 
  theme(axis.line = element_line(colour = "black", linetype=1),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

nogshanfroh_int <- lmer(exp(Shannon) ~ CL_LargeFROH + Mother_FROH + Father_FROH+ Social_FROH + EPP +SamplingAge2  + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled  + SampleYear+ (1|BirdID)  + (1|MotherID) + (1|FatherID)+ (1|SocialFather), data=NOGrarefyfrohalpha)
summary(nogshanfroh_int)
tbl_regression(nogshanfroh_int, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
  modify_column_hide(column = conf.low) %>%
  modify_column_unhide(column = c(std.error,df,statistic)) %>%
  add_glance_table(include = nobs) 
r.squaredGLMM(nogshanfroh_int)


# EPP nog richness
NOGrarefyfrohalphaEPP <- NOGrarefyfrohalpha %>% filter(EPP %in% "EPP")
nogobsfrohEPP_int <- lmer(Observed_scaled ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH +SamplingAge2  + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled  + SampleYear + (1|BirdID)  + (1|MotherID) + (1|FatherID) + (1|SocialFather), data=NOGrarefyfrohalphaEPP)
summary(nogobsfrohEPP_int)
r.squaredGLMM(nogobsfrohEPP_int)

# inter nog beta ----
NOGpfroh_int <- NOGpfroh %>% filter_sample_data(!is.na(Mother_FROH) & !is.na(Father_FROH) & !is.na(CL_LargeFROH))
NOGfrohrare_int <- transform(NOGpfroh_int,"compositional") %>% core_members(., detection = 0, prevalence = 0.05)
NOGfrohCLR_int <- prune_taxa(NOGfrohrare_int,NOGpfroh_int) %>% transform(.,"clr") %>% filter_sample_data(!is.na(CL_LargeFROH))

NOGfrohCLR_int_mat <-vegan_otu(NOGfrohCLR_int)
NOGfrohCLR_int_st <- as(sample_data(NOGfrohCLR_int),"data.frame") %>% 
  mutate(survive = as.factor(survive)) %>% group_by(BirdID) %>%
  mutate(deltaAge = capage - mean(capage), meanAge = mean(capage),TerminalYearbird = case_when(any(TerminalYear %in% "1") ~ "1", TRUE ~ "0")) %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH,capage,Mother_FROH,Father_FROH,Social_FROH,EPP)
n_distinct(NOGfrohCLR_int_st$BirdID)

permfroh_int <- how(nperm = 9999, blocks = NOGfrohCLR_int_st$BirdID)
set.seed(888)
NOGfrohCLR_int_perm<- adonis2(NOGfrohCLR_int_mat ~ CL_LargeFROH + Mother_FROH + Father_FROH*EPP + Social_FROH + EPP + capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled , data=NOGfrohCLR_int_st, permutations = permfroh_int, method = "euclidean", by= "margin")
NOGfrohCLR_int_perm

#NOGfrohCLR_int_perm2 <- adonis2(NOGfrohCLR_int_mat ~ CL_LargeFROH*SexEstimate + Mother_FROH*SexEstimate + Father_FROH*SexEstimate + capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled , data=NOGfrohCLR_int_st, permutations = permfroh_int, method = "euclidean", by= "margin")
#NOGfrohCLR_int_perm2 #not sig

#NOGfrohCLR_int_perm3 <- adonis2(NOGfrohCLR_int_mat ~ CL_LargeFROH + I(CL_LargeFROH^2) + Mother_FROH  + Father_FROH + SamplingAge + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled , data=NOGfrohCLR_int_st, permutations = permfroh_int, method = "euclidean", by= "margin")
#NOGfrohCLR_int_perm3

#NOG EPP
NOGfrohCLR_intEPP <- NOGfrohCLR_int %>% filter_sample_data(EPP %in% "EPP")
NOGfrohEPPCLR_int_mat <-vegan_otu(NOGfrohCLR_intEPP)
NOGfrohEPPCLR_int_st <- as(sample_data(NOGfrohCLR_intEPP),"data.frame") %>% 
  mutate(survive = as.factor(survive)) %>% group_by(BirdID) %>%
  mutate(deltaAge = capage - mean(capage), meanAge = mean(capage),TerminalYearbird = case_when(any(TerminalYear %in% "1") ~ "1", TRUE ~ "0")) %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH,capage,Mother_FROH,Father_FROH,Social_FROH,EPP)
n_distinct(NOGfrohEPPCLR_int_st$BirdID)

permfrohEPP_int <- how(nperm = 9999, blocks = NOGfrohEPPCLR_int_st$BirdID)
set.seed(888)
NOGfrohEPPCLR_int_perm<- adonis2(NOGfrohEPPCLR_int_mat ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH+ capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled , data=NOGfrohEPPCLR_int_st, permutations = permfrohEPP_int, method = "euclidean", by= "margin")
NOGfrohEPPCLR_int_perm

#NOG WPP
NOGfrohCLR_intWPP <- NOGfrohCLR_int %>% filter_sample_data(EPP %in% "WPP")
NOGfrohWPPCLR_int_mat <-vegan_otu(NOGfrohCLR_intWPP)
NOGfrohWPPCLR_int_st <- as(sample_data(NOGfrohCLR_intWPP),"data.frame") %>% 
  mutate(survive = as.factor(survive)) %>% group_by(BirdID) %>%
  mutate(deltaAge = capage - mean(capage), meanAge = mean(capage),TerminalYearbird = case_when(any(TerminalYear %in% "1") ~ "1", TRUE ~ "0")) %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH,capage,Mother_FROH,Father_FROH,Social_FROH,EPP)
n_distinct(NOGfrohWPPCLR_int_st$BirdID)

permfrohWPP_int <- how(nperm = 9999, blocks = NOGfrohWPPCLR_int_st$BirdID)
set.seed(888)
NOGfrohWPPCLR_int_perm<- adonis2(NOGfrohWPPCLR_int_mat ~ CL_LargeFROH + Mother_FROH + Father_FROH + capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled , data=NOGfrohWPPCLR_int_st, permutations = permfrohWPP_int, method = "euclidean", by= "margin")
NOGfrohWPPCLR_int_perm

# int NOG DAA ----
NOGfrohcore_int <- transform(NOGpfroh_int,"compositional") %>% core_members(., detection = 0.001, prevalence = 0.5)
NOGfroh_no_int <- prune_taxa(NOGfrohcore_int,NOGpfroh_int) %>% filter_sample_data(!is.na(CL_LargeFROH))

# aldex2
NOGfroh_nocoremat_int <- round(data.frame(otu_table(NOGfroh_no_int)))
NOGfroh_nocorest_int <- data.frame(sample_data(NOGfroh_no_int))
mmNOG_int <- model.matrix(~  CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled, NOGfroh_nocorest_int) 
x.aldexNOG_int <- ALDEx2::aldex(NOGfroh_nocoremat_int, mmNOG_int, mc.samples=200, test="glm", effect=TRUE, include.sample.summary=FALSE, denom="all", verbose=FALSE, paired.test=FALSE, gamma=NULL)

x.aldexNOGfroh_int <- x.aldexNOG_int %>% dplyr::select(contains("FROH")) %>% rownames_to_column("OTU") %>% rename(pval = CL_LargeFROH.pval.padj ,) %>% mutate(direct = case_when(CL_LargeFROH.Est < 0 & pval < 0.05 ~ "Negative_LFC", CL_LargeFROH.Est > 0 & pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),cog = case_when(pval < 0.05 ~ OTU)) %>% mutate(taxonsig = case_when(pval < 0.1 ~ OTU)) #%>% merge(.,Chuen_new_COG_tax,by.x="cog",by.y="COG",all.x=T ) 
glimpse(x.aldexNOGfroh_int)


indfrohnogaldexplot  <- ggplot(x.aldexNOGfroh_int, aes(x= CL_LargeFROH.Est,y=  -log(pval),color=direct, label=cog)) +
  geom_point(size =3) +
  geom_text_repel(size=3, colour="black") +
  ggtitle("")+
  xlab("Log fold change individual FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldexNOGfroh_intmother <- x.aldexNOGfroh_int %>% dplyr::rename(Mother_pval = Mother_FROH.pval.padj) %>% mutate(motherdirect = case_when(Mother_FROH.Est < 0 & Mother_pval < 0.05 ~ "Negative_LFC", Mother_FROH.Est > 0 & Mother_pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),mothercog = case_when(Mother_pval < 0.05 ~ OTU)) #%>% merge(.,Chuen_new_COG_tax,by.x="mothercog",by.y="COG",all.x=T ) 

motherfrohnogaldexplot  <- ggplot(x.aldexNOGfroh_intmother, aes(x= Mother_FROH.Est,y=  -log(Mother_pval),color=motherdirect, label=mothercog)) +
  geom_point(size =3) +
  geom_text_repel(size=3, colour="black") +
  ggtitle("")+
  xlab("Log fold change Mother's FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldexNOGfroh_intFather <- x.aldexNOGfroh_int %>% dplyr::rename(Father_pval = Father_FROH.pval.padj) %>% mutate(Fatherdirect = case_when(Father_FROH.Est < 0 & Father_pval < 0.05 ~ "Negative_LFC", Father_FROH.Est > 0 & Father_pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),Fathercog = case_when(Father_pval < 0.05 ~ OTU)) #%>% merge(.,Chuen_new_COG_tax,by.x="Fathercog",by.y="COG",all.x=T ) 

Fatherfrohnogaldexplot  <- ggplot(x.aldexNOGfroh_intFather, aes(x= Father_FROH.Est,y=  -log(Father_pval),color=Fatherdirect, label=Fathercog)) +
  geom_point(size =3) +
  geom_text_repel(size=3, colour="black") +
  ggtitle("")+
  xlab("Log fold change Genetic Father's FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldexNOGfroh_intsocFather <- x.aldexNOGfroh_int %>% dplyr::rename(Social_pval = Social_FROH.pval.padj) %>% mutate(Socialdirect = case_when(Social_FROH.Est < 0 & Social_pval < 0.05 ~ "Negative_LFC", Social_FROH.Est > 0 & Social_pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),Socialcog = case_when(Social_pval < 0.05 ~ OTU)) #%>% merge(.,Chuen_new_COG_tax,by.x="Socialcog",by.y="COG",all.x=T ) 

Socialfrohnogaldexplot  <- ggplot(x.aldexNOGfroh_intsocFather, aes(x= Social_FROH.Est,y=  -log(Social_pval),color=Socialdirect, label=Socialcog)) +
  geom_point(size =3) +
  geom_text_repel(size=3, colour="black") +
  ggtitle("")+
  xlab("Log fold change Social Father's FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))


ggarrange(indfrohnogaldexplot,motherfrohnogaldexplot,Fatherfrohnogaldexplot,Socialfrohnogaldexplot, legend="none",labels=c("I","J","K","L"), common.legend = T, ncol=4)

# mpa ----
mpapL7 <- read_rds("InputTables/mpapL7.rds")

mpapL7.bac <- subset_taxa(mpapL7, Kingdom %in% "k__Bacteria") %>% filter_sample_data(Type%in%"F") %>% mutate_sample_data(Age_scaled = arm::rescale(SamplingAge,"center"),Timeinfridge_scaled = arm::rescale(Timeinfridge, "center"),CatchTime_scaled = arm::rescale(CatchTime, "center"),TQcorrected_scaled = arm::rescale(TQcorrected, "center"), capage=pmin(SamplingAge,12))

mpapL7.bacpfsampledata <- data.frame(sample_data(mpapL7.bac)) %>% rownames_to_column("Rownames") %>% filter(!(Rownames %in% c("SW1168","SW1183")))

mpal7froh <- merge(mpapL7.bacpfsampledata,FROH_intergen, by="BirdID", all.x=T) %>% column_to_rownames("Rownames") #%>% filter(Coverage >2)

mpal7froh %>% filter(!is.na(CL_LargeFROH)) %>% distinct(BirdID) %>% nrow()

mpafroh <- phyloseq(tax_table(mpapL7.bac),otu_table(mpapL7.bac),sample_data(mpal7froh)) %>% mutate_sample_data(SamplingAge2 = round(SamplingAge)) %>% filter_sample_data(Coverage > 0.1 & !is.na(CL_LargeFROH)) %>%
  mutate_sample_data(SexEstimate=as.factor(SexEstimate))

#write_rds(mpafroh, "InputTables/mpafroh.rds")

mpafroh <- readRDS("InputTables/mpafroh.rds")

#mpa alpha
 mpafrohrarefy <- rarefy_even_depth(mpafroh, rngseed=88,sample.size = 5500, replace=F)
# 
 mpafrohalpha <- alpha_estimate(mpafrohrarefy) %>% mutate(cutage = pmin(SamplingAge,10))
# n_distinct(mpafrohalpha$BirdID) # 82 birds 
# ggplot(mpafrohalpha, aes(x=Observed)) + geom_histogram()
# 
# mpaobs <- glmer.nb(Observed ~ CL_LargeFROH + SamplingAge+ season + SexEstimate + Timeinfridge_scaled + CatchTime_scaled + SampleYear  + (1|BirdID), data=mpafrohalpha,nAGQ=0)
# summary(mpaobs)
# vif(mpaobs)
# anova(mpaobs)
# car::Anova(mpaobs, type = 3)
# simulateResiduals(mpaobs,plot=T)
# r.squaredGLMM(mpaobs)
# tbl_regression(mpaobs, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
#   modify_column_hide(column = conf.low) %>%
#   modify_column_unhide(column = c(std.error,statistic)) %>%
#   add_glance_table(include = nobs) 
# 
# ggplot(mpafrohalpha, aes(x=Shannon)) + geom_histogram()
# mpashan <- lmer(Shannon ~ CL_LargeFROH + SamplingAge+ season + SexEstimate + Timeinfridge_scaled + CatchTime_scaled + SampleYear    + (1|BirdID), data=mpafrohalpha )
# summary(mpashan)
# vif(mpashan)
# Anova(mpashan, type = "III")
# simulateResiduals(mpashan,plot=T)
# r.squaredGLMM(mpashan)
# tbl_regression(mpashan, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
#   modify_column_hide(column = conf.low) %>%
#   modify_column_unhide(column = c(std.error,df,statistic)) %>%
#   add_glance_table(include = nobs) 
# 
# # mpa beta 
# mpafroh_core_members <- transform(mpafroh,"compositional") %>% core_members(., detection = 0.00001, prevalence = 0.05)
# mpafrohCLR <-  prune_taxa(mpafroh_core_members,mpafroh) %>% transform(.,"clr")
# 
# mpafrohCLRord <- ordinate(mpafrohCLR, method="RDA",distance = "euclidean")
# 
# plot_ordination(mpafrohCLR,mpafrohCLRord,axes = 1:2 ,color="CL_LargeFROH") + scale_color_gradientn(colors=c("blue","red","green"))
# 
# mpafrohCLRmat <-vegan_otu(mpafrohCLR)
# mpafrohCLR_st <- as(sample_data(mpafrohCLR),"data.frame") %>% 
#   mutate(survive = as.factor(survive)) %>% group_by(BirdID) %>%
#   mutate(deltaAge = capage - mean(capage), meanAge = mean(capage),TerminalYearbird = case_when(any(TerminalYear %in% "1") ~ "1", TRUE ~ "0")) %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH,capage)
# 
# ggplot(mpafrohCLR_st,aes(CL_LargeFROH)) + geom_histogram()
# n_distinct(mpafrohCLR_st$BirdID)
# 
# permmpafroh <- how(nperm = 9999, blocks = mpafrohCLR_st$BirdID)
# set.seed(888)
# mpafrohCLRperm0<- adonis2(mpafrohCLRmat ~ CL_LargeFROH + capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled, data=mpafrohCLR_st, permutations = permmpafroh, method = "euclidean", by= "margin")
# mpafrohCLRperm0
# 
# mpafrohCLRperm1<- adonis2(mpafrohCLRmat ~ CL_LargeFROH + I(CL_LargeFROH^2) + SamplingAge + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled    , data=mpafrohCLR_st, permutations = permmpafroh, method = "euclidean", by= "margin")
# mpafrohCLRperm1

# mpa aldex2 ----
# mpafrohCLR_no <-  prune_taxa(mpafroh_core_members,mpafroh) 
# mpataxtab <- data.frame(tax_table(mpafrohCLR_no)) %>% rownames_to_column("cog")
# # aldex2
# mpafrohCLR_nocoremat <- round(data.frame(otu_table(mpafrohCLR_no)))
# mpafrohCLR_nocorest <- data.frame(sample_data(mpafrohCLR_no))
# mmmpa <- model.matrix(~  CL_LargeFROH + I(CL_LargeFROH^2) + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled, mpafrohCLR_nocorest) 
# x.aldexmpa <- ALDEx2::aldex(mpafrohCLR_nocoremat, mmmpa, mc.samples=200, test="glm", effect=TRUE, include.sample.summary=FALSE, denom="all", verbose=FALSE, paired.test=FALSE, gamma=NULL)
# 
# x.aldexmpafroh <- x.aldexmpa %>% dplyr::select(contains("FROH")) %>% rownames_to_column("OTU") %>% rename(pval = CL_LargeFROH.pval,) %>% mutate(direct = case_when(CL_LargeFROH.Est < 0 & pval < 0.05 ~ "Negative_LFC", CL_LargeFROH.Est > 0 & pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),cog = case_when(pval < 0.05 ~ OTU)) %>% mutate(taxonsig = case_when(pval < 0.1 ~ OTU)) %>% merge(.,mpataxtab,by="cog",all.x=T)
# 
# x.aldexmpafrohsigs <- x.aldexmpafroh %>% filter(pval < 0.05) 
# 
# frohmpaaldexplot  <- ggplot(x.aldexmpafroh, aes(x= CL_LargeFROH.Est,y=  -log(pval),color=direct, label=Species)) +
#   geom_point(size =3) +
#   geom_text_repel(size=3, colour="black") +
#   ggtitle("")+
#   xlab("Log fold change FROH") +
#   ylab("-log(p-value)")+
#   scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
#   theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))
# 
# ggarrange(frohmpaaldexplot,frohnogaldexplot, labels = c("A","B"))


# intergenerational mpa ----

# inter mpa alpha ----
mpaobs_int <- glmer.nb(Observed ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + EPP + SamplingAge+ season + SexEstimate + Timeinfridge_scaled + CatchTime_scaled + SampleYear  + (1|BirdID)  + (1|MotherID) + (1|FatherID), data=mpafrohalpha,nAGQ=0)
summary(mpaobs_int)
vif(mpaobs_int)
anova(mpaobs_int)
car::Anova(mpaobs_int, type = 3)
simulateResiduals(mpaobs_int,plot=T)
tbl_regression(mpaobs_int, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
  modify_column_hide(column = conf.low) %>%
  modify_column_unhide(column = c(std.error,statistic)) %>%
  add_glance_table(include = nobs) 
r.squaredGLMM(mpaobs_int)
mpaobs_intdata <- ggpredict(mpaobs_int, terms=c("CL_LargeFROH [all]"),bias_correction = T)
mpaobs_intdataplot <- plot(mpaobs_intdata,show_data=T) + 
  labs(x="Individual inbreeding coefficient", y="Metagenomic species richness", title = "") +
  theme_tufte(base_size = 15, base_family = "Arial")+ 
  theme(axis.line = element_line(colour = "black", linetype=1),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))


ggplot(mpafrohalpha, aes(x=Shannon)) + geom_histogram()
mpashan_int <- lmer(Shannon ~ CL_LargeFROH + Mother_FROH + Father_FROH  + Social_FROH + EPP + SamplingAge+ season + SexEstimate + Timeinfridge_scaled + CatchTime_scaled + SampleYear + (1|BirdID)  + (1|MotherID) + (1|FatherID)+ (1|SocialFather), data=mpafrohalpha )
summary(mpashan_int)
vif(mpashan_int)
Anova(mpashan_int, type = "III")
simulateResiduals(mpashan_int,plot=T)
tbl_regression(mpashan_int, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
  modify_column_hide(column = conf.low) %>%
  modify_column_unhide(column = c(std.error,df,statistic)) %>%
  add_glance_table(include = nobs)
r.squaredGLMM(mpashan_int)

# EPP
mpafrohalphaEPP <- mpafrohalpha %>% filter(EPP %in% "EPP")
mpaobs_int_EPP <- glmer.nb(Observed ~ CL_LargeFROH + Mother_FROH + Father_FROH +Social_FROH + SamplingAge+ season + SexEstimate + Timeinfridge_scaled + CatchTime_scaled + SampleYear  + (1|BirdID)  + (1|MotherID) + (1|FatherID), data=mpafrohalphaEPP,nAGQ=0)
summary(mpaobs_int_EPP)
r.squaredGLMM(mpaobs_int_EPP)
mpashan_int_EPP <- lmer(Shannon ~ CL_LargeFROH + Mother_FROH + Father_FROH  +Social_FROH + SamplingAge+ season + SexEstimate + Timeinfridge_scaled + CatchTime_scaled + SampleYear + (1|BirdID)  + (1|MotherID) + (1|FatherID)+ (1|SocialFather), data=mpafrohalphaEPP )
summary(mpashan_int_EPP)

# inter mpa beta ----
mpafroh_int <- mpafroh %>% filter_sample_data(!is.na(Mother_FROH) & !is.na(Father_FROH) & !is.na(CL_LargeFROH))
mpafroh_core_members_int <- transform(mpafroh_int,"compositional") %>% core_members(., detection = 0.0001, prevalence = 0.05)
mpafrohCLR_int <-  prune_taxa(mpafroh_core_members_int,mpafroh_int) %>% transform(.,"clr") 

mpafrohCLRmat_int <-vegan_otu(mpafrohCLR_int)
mpafrohCLR_st_int <- as(sample_data(mpafrohCLR_int),"data.frame") %>% 
  mutate(survive = as.factor(survive)) %>% group_by(BirdID) %>%
  mutate(deltaAge = capage - mean(capage), meanAge = mean(capage),TerminalYearbird = case_when(any(TerminalYear %in% "1") ~ "1", TRUE ~ "0")) %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH,capage,Mother_FROH,Father_FROH,Social_FROH,EPP)
n_distinct(mpafrohCLR_st_int$BirdID)

ggplot(mpafrohCLR_st_int, aes(Father_FROH)) + geom_histogram()

permmpafroh_int <- how(nperm = 9999, blocks = mpafrohCLR_st_int$BirdID)
set.seed(888)
mpafrohCLR_intperm0<- adonis2(mpafrohCLRmat_int ~ CL_LargeFROH + Mother_FROH + Father_FROH*EPP + Social_FROH + EPP + capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled, data=mpafrohCLR_st_int, permutations = permmpafroh_int, method = "euclidean", by="margin")
mpafrohCLR_intperm0

#mpafrohCLR_intperm1<- adonis2(mpafrohCLRmat_int ~ CL_LargeFROH + I(CL_LargeFROH^2) + Mother_FROH + Father_FROH+ capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled, data=mpafrohCLR_st_int, permutations = permmpafroh_int, method = "euclidean", by= "margin")
#mpafrohCLR_intperm1

# mpa EPP
mpafrohCLR_intEPP <- mpafrohCLR_int %>% filter_sample_data(EPP %in% "EPP")
mpafrohCLR_intEPPmat_int <-vegan_otu(mpafrohCLR_intEPP)
mpafrohCLR_intEPP_st_int <- as(sample_data(mpafrohCLR_intEPP),"data.frame") %>% 
  mutate(survive = as.factor(survive)) %>% group_by(BirdID) %>%
  mutate(deltaAge = capage - mean(capage), meanAge = mean(capage),TerminalYearbird = case_when(any(TerminalYear %in% "1") ~ "1", TRUE ~ "0")) %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH,capage,Mother_FROH,Father_FROH,Social_FROH,EPP)
n_distinct(mpafrohCLR_intEPP_st_int$BirdID)

permmpafrohEPP_int <- how(nperm = 9999, blocks = mpafrohCLR_intEPP_st_int$BirdID)
set.seed(888)
mpafrohEPPCLR_intperm0<- adonis2(mpafrohCLR_intEPPmat_int ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH+ capage + season + SampleYear  + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled, data=mpafrohCLR_intEPP_st_int, permutations = permmpafrohEPP_int, method = "euclidean", by= "margin")
mpafrohEPPCLR_intperm0

## inter mpa DAA ----
# int mpa DAA ----
mpafroh_no_int <-  prune_taxa(mpafroh_core_members_int,mpafroh_int) 
# aldex2
mpafroh_nocoremat_int <- round(data.frame(otu_table(mpafroh_no_int)))
mpafroh_nocorest_int <- data.frame(sample_data(mpafroh_no_int))
mmmpa_int <- model.matrix(~  CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled, mpafroh_nocorest_int) 
x.aldexmpa_int <- ALDEx2::aldex(mpafroh_nocoremat_int, mmmpa_int, mc.samples=200, test="glm", effect=TRUE, include.sample.summary=FALSE, denom="all", verbose=FALSE, paired.test=FALSE, gamma=NULL)

glimpse(x.aldexmpa_int)

x.aldexmpafroh_int <- x.aldexmpa_int %>% dplyr::select(contains("FROH")) %>% rownames_to_column("OTU") %>% rename(pval = CL_LargeFROH.pval.padj) %>% mutate(direct = case_when(CL_LargeFROH.Est < 0 & pval < 0.05 ~ "Negative_LFC", CL_LargeFROH.Est > 0 & pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),cog = case_when(pval < 0.05 ~ OTU)) %>% mutate(taxonsig = case_when(pval < 0.1 ~ OTU)) 

x.aldexmpafroh_intind <- x.aldexmpafroh_int #%>% merge(.,mpataxtab,by="cog",all.x=T)

indfrohmpaaldexplot  <- ggplot(x.aldexmpafroh_intind, aes(x= CL_LargeFROH.Est,y=  -log(pval),color=direct)) +
  geom_point(size =3) +
  ggtitle("")+
  xlab("Log fold change individual's FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldexmpafroh_intmother <- x.aldexmpafroh_int %>% dplyr::rename(Mother_pval = Mother_FROH.pval.padj ) %>% mutate(motherdirect = case_when(Mother_FROH.Est < 0 & Mother_pval < 0.05 ~ "Negative_LFC", Mother_FROH.Est > 0 & Mother_pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),mothercog = case_when(Mother_pval < 0.05 ~ OTU)) #%>% merge(.,mpataxtab,by.x="mothercog",by.y="cog",all.x=T ) 

motherfrohmpaaldexplot  <- ggplot(x.aldexmpafroh_intmother, aes(x= Mother_FROH.Est,y=  -log(Mother_pval),color=motherdirect)) +
  geom_point(size =3) +
  ggtitle("")+
  xlab("Log fold change Mother's FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldexmpafroh_intFather <- x.aldexmpafroh_int %>% dplyr::rename(Father_pval = Father_FROH.pval.padj ) %>% mutate(Fatherdirect = case_when(Father_FROH.Est < 0 & Father_pval < 0.05 ~ "Negative_LFC", Father_FROH.Est > 0 & Father_pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),Fathercog = case_when(Father_pval < 0.05 ~ OTU)) #%>% merge(.,mpataxtab,by.x="Fathercog",by.y="cog",all.x=T ) 

Fatherfrohmpaaldexplot  <- ggplot(x.aldexmpafroh_intFather, aes(x= Father_FROH.Est,y=  -log(Father_pval),color=Fatherdirect)) +
  geom_point(size =3) +
  ggtitle("")+
  xlab("Log fold change Genetic Father's FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldexmpafroh_intsocFather <- x.aldexmpafroh_int %>% dplyr::rename(Social_pval = Social_FROH.pval.padj ) %>% mutate(Socialdirect = case_when(Social_FROH.Est < 0 & Social_pval < 0.05 ~ "Negative_LFC", Social_FROH.Est > 0 & Social_pval < 0.05 ~ "Positive_LFC", TRUE ~ "p > 0.05"),Socialcog = case_when(Social_pval < 0.05 ~ OTU)) #%>% merge(.,mpataxtab,by.x="Socialcog",by.y="cog",all.x=T ) 

Socialfrohmpaaldexplot  <- ggplot(x.aldexmpafroh_intsocFather, aes(x= Social_FROH.Est,y=  -log(Social_pval),color=Socialdirect)) +
  geom_point(size =3) +
  ggtitle("")+
  xlab("Log fold change Social Father's FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("Positive_LFC"="deepskyblue2","Negative_LFC"="orangered3","p > 0.05"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

ggarrange(indfrohmpaaldexplot,motherfrohmpaaldexplot,Fatherfrohmpaaldexplot,Socialfrohmpaaldexplot, legend="none",labels=c("E","F","G","H"), common.legend = T, ncol=4)
ggarrange(motherfrohmpaaldexplot,Fatherfrohmpaaldexplot, legend="bottom",labels=c("A","B"), common.legend = T)

# # social mpa father ----
# mpafroh_intsoc <- mpafroh_int %>% filter_sample_data(samefather %in% "different") %>% filter_sample_data(!is.na(Mother_FROH) & !is.na(Father_FROH) & !is.na(CL_LargeFROH))
# 
# mpafroh_intsoccoremembs <- transform(mpafroh_intsoc,"compositional") %>% core_members(.,detection = 0.0000, prevalence = 0.05)
# mpafrohclr_intsoc <- prune_taxa(mpafroh_intsoccoremembs, mpafroh_intsoc) %>% transform(.,"clr")
# 
# mpafrohclr_intsocmat <-vegan_otu(mpafrohclr_intsoc)
# mpafrohclr_intsoc_st <- as(sample_data(mpafrohclr_intsoc),"data.frame") %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH, Mother_FROH,Father_FROH,SocialFather,Social_FROH) %>% mutate(SampleYear = as.factor(SampleYear), cutage = pmin(SamplingAge,12))
# n_distinct(mpafrohclr_intsoc_st$BirdID)
# 
# mpapermfroh2intsoc <- how(nperm = 9999, blocks = mpafrohclr_intsoc_st$BirdID)
# set.seed(888)
# 
# mpafrohclr_intsoc_perm<- adonis2(mpafrohclr_intsocmat ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=mpafrohclr_intsoc_st, permutations = mpapermfroh2intsoc, method = "euclidean", by= "margin")
# mpafrohclr_intsoc_perm
# 
# mpafrohclr_intsoc_perm2<- adonis2(mpafrohclr_intsocmat ~ CL_LargeFROH + I(CL_LargeFROH^2) + Mother_FROH  + I(Mother_FROH^2)+ Father_FROH+ I(Father_FROH^2) + Social_FROH + I(Social_FROH^2) + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=mpafrohclr_intsoc_st, permutations = mpapermfroh2intsoc, method = "euclidean", by= "margin")
# mpafrohclr_intsoc_perm2
# 
# mpafrohclr_intsoc_perm3<- adonis2(mpafrohclr_intsocmat ~ CL_LargeFROH + Mother_FROH  + I(Mother_FROH^2)+ Father_FROH+ I(Father_FROH^2) + Social_FROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=mpafrohclr_intsoc_st, permutations = mpapermfroh2intsoc, method = "euclidean", by= "margin")
# mpafrohclr_intsoc_perm3



# alpha plot ----
ggarrange(mpaobs_intdataplot,nogobsfroh_intdataplot, labels=c("A","B"))
