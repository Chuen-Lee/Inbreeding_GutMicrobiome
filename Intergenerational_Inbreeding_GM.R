# intergenerational inbreeding
# author: Chuen Zhang Lee
#libraries
library("plotly")
library("ggpubr")
library("tidyverse")
library("microbiome")
library("speedyseq")
library("arm")
library("vegan")
library("lmerTest")
library("DHARMa")
library("car")
library("ggeffects")
library("ggthemes")
library("MuMIn")
library("ggpubr")
library("ggrepel")
library("ggVennDiagram")
library("plotly")
library("gtsummary")
library("ecodist")
library("algatr")

FROH_intergen <- read_csv("Output/FROH_intergen.csv") %>% mutate(EPP = case_when(samefather %in% c("same","missing") ~ "WPP", samefather %in% "different" ~ "EPP"))

FROH_intergen %>% summarise(mean(CL_LargeFROH,na.rm=T), median(CL_LargeFROH,na.rm=T),quantile(CL_LargeFROH,na.rm=T, 0.75))

## functions ----
vegan_otu <- function(physeq) {
  OTU <- otu_table(physeq)
  if (taxa_are_rows(OTU)) {
    OTU <- t(OTU)
  }
  return(as(OTU, "matrix"))
}

alpha_estimate <- function(physeq) {
  ttt <- transform_sample_counts(physeq, function(x) round(x, 0))
  richnessEstRare<-estimate_richness(ttt, split=TRUE, measures= c("Chao1", "Shannon", "Observed"))
  RareMeta <- as.data.frame(sample_data(ttt))
  RareMeta$Chao1 <- richnessEstRare$Chao1
  RareMeta$Shannon <- richnessEstRare$Shannon
  RareMeta$Observed <- richnessEstRare$Observed
  AlphaMeta <- as_tibble(RareMeta) %>% mutate(TerminalYear = as.factor(TerminalYear)) %>% mutate(Timeinfridge = as.numeric(Timeinfridge)) %>% 
    mutate(CatchTime = tidyr::replace_na(CatchTime, 43292)) %>% mutate(CatchTime = as.numeric(CatchTime))
  return(AlphaMeta)
}

# 16s 
# genomics 16s ----
physeq4 <- readRDS("~/Library/CloudStorage/OneDrive-UniversityofEastAnglia/Chuen_PhD/R_analysis/HostGenetics/InputTables/physeq4.rds")
physeq4A <- subset_samples(physeq4, Ageclass %in% c("A","SA"))
physeq_Asd <- data.frame(sample_data(physeq4A)) %>% rownames_to_column("Rownames") %>% dplyr::rename(season=Season,Timeinfridge=TimeAt4Degrees,CatchTime=MinutesSinceSunrise, SamplingAge = AgeYears) %>% mutate(Timeinfridge_scaled = arm::rescale(Timeinfridge),CatchTime_scaled = arm::rescale(CatchTime), TQcorrected_scaled = arm::rescale(TQcorrected) ) %>% arrange(desc(SamplingAge)) 
physeq_A_froh <- merge(physeq_Asd,FROH_intergen, by=c("BirdID"),all.x=T)  %>% filter(!is.na(CL_LargeFROH)) %>% group_by(BirdID) %>% dplyr::arrange(desc("SamplingAge"), .by_group = T) %>% distinct(BirdID,.keep_all = T) %>% ungroup %>% column_to_rownames("Rownames")

# physeq with repeated samples
physeq_A_froh_re <- merge(physeq_Asd,FROH_intergen, by=c("BirdID"),all.x=T) %>% filter(!is.na(CL_LargeFROH)) %>% group_by(BirdID) %>% dplyr::arrange(desc("SamplingAge"), .by_group = T) %>% ungroup %>% column_to_rownames("Rownames")

physeq_A_froh_re %>% distinct(BirdID) %>% nrow()

physeq_Afroh_re <- phyloseq(tax_table(physeq4A),otu_table(physeq4A),sample_data(physeq_A_froh_re),phy_tree(physeq4A)) %>% 
  filter_sample_data(Coverage > 0.1) %>%
  mutate_sample_data(SexEstimate=as.factor(SexEstimate))

physeq_Afroh2_re <- physeq_Afroh_re %>% filter_sample_data(!is.na(CL_LargeFROH)) 

# 16S alpha diversity froh ----
# physeq_Afrohrarefy <- rarefy_even_depth(physeq_Afroh_re, rngseed=88,sample.size = 8000, replace=F )
# 
# physeq_Afrohpalpha <- alpha_estimate(physeq_Afrohrarefy)%>% mutate_at(vars(contains('Ase')), as.factor) %>% mutate(SampleYear = as.factor(SampleYear)) %>% mutate(cutage = pmin(SamplingAge,10)) %>% filter(!is.na(CL_LargeFROH)) %>% mutate(TQcorrected_scaled = case_when(is.na(TQcorrected_scaled) ~ 0, TRUE ~ TQcorrected_scaled))
# 
# n_distinct(physeq_Afrohpalpha$BirdID)
# 
# ggplot(physeq_Afrohpalpha, aes(x=Observed)) + geom_histogram()
# physeqfrohobs <- glmer.nb(Observed ~ CL_LargeFROH + cutage + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled+ SampleYear + (1|BirdID), data=physeq_Afrohpalpha,nAGQ=0 )
# summary(physeqfrohobs)
# car::Anova(physeqfrohobs,type="III")
# vif(physeqfrohobs)
# simulateResiduals(physeqfrohobs, plot=T)
# r.squaredGLMM(physeqfrohobs)
# tbl_regression(physeqfrohobs, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
#   modify_column_hide(column = conf.low) %>%
#   modify_column_unhide(column = c(std.error,statistic)) %>%
#   add_glance_table(include = nobs) 
# 
# physeqfrohshan <- lmer(Shannon ~ CL_LargeFROH  + cutage + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled+ SampleYear + (1|BirdID), data=physeq_Afrohpalpha)
# summary(physeqfrohshan)
# vif(physeqfrohshan)
# simulateResiduals(physeqfrohshan, plot=T)
# r.squaredGLMM(physeqfrohshan)
# tbl_regression(physeqfrohshan, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
#   modify_column_hide(column = conf.low) %>%
#   modify_column_unhide(column = c(std.error,statistic)) %>%
#   add_glance_table(include = nobs) 
# 
# # 16s beta with froh ----
 # physeq_Afroh2_recoremembs <- transform(physeq_Afroh2_re,"compositional") %>% core_members(.,detection = 0.0000, prevalence = 0.05)
 # physeq_Afrohclr_re <- prune_taxa(physeq_Afroh2_recoremembs, physeq_Afroh2_re) %>% transform(.,"clr") %>% filter_sample_data(!is.na(CL_LargeFROH)) %>% mutate_sample_data(TQcorrected_scaled = case_when(is.na(TQcorrected_scaled) ~ 0, TRUE ~ TQcorrected_scaled)) %>% mutate_sample_data(CL_LargeFROH_cat = case_when(CL_LargeFROH <= 0.21 ~ "<=0.21",TRUE ~ ">0.21"))
# 
# physeq_Afrohclrord <- ordinate(physeq_Afrohclr_re, method="RDA",distance = "euclidean")
# 
# plot_ordination(physeq_Afrohclr_re,physeq_Afrohclrord, color="CL_LargeFROH") + scale_color_gradientn(colors=c("skyblue","maroon","gold"))
# 
# CL_LargeFROHcatdf <- plot_ordination(physeq_Afrohclr_re,physeq_Afrohclrord, color="CL_LargeFROH_cat",justDF = T) %>% dplyr::group_by(CL_LargeFROH_cat) %>% dplyr::summarise(meanPC1 = mean(PC1),sePC1=(sd(PC1)/sqrt(n())), meanPC2 = mean(PC2),sePC2=(sd(PC2)/sqrt(n())))
# plot_ordination(physeq_Afrohclr_re,physeq_Afrohclrord, color="CL_LargeFROH_cat")  + geom_linerange(data=CL_LargeFROHcatdf, aes(x=meanPC1, y=meanPC2,ymin=(meanPC2-sePC2),ymax=meanPC2+sePC2),inherit.aes = F) + geom_linerange(data=CL_LargeFROHcatdf, aes(x=meanPC1, y=meanPC2, xmin=meanPC1-sePC1, xmax = meanPC1+sePC1),inherit.aes = F) + geom_point(data=CL_LargeFROHcatdf, aes(meanPC1,meanPC2, fill=CL_LargeFROH_cat), shape=23, stroke=1, size=5, colour="black") + scale_color_colorblind() + scale_fill_colorblind() + theme_tufte(base_size = 15, base_family = "Arial") + theme(axis.line = element_line(colour = "black", linetype=1)) 
# 
 # physeq_Afrohclrmat <-vegan_otu(physeq_Afrohclr_re)
 # physeq_Afrohclr_st <- as(sample_data(physeq_Afrohclr_re),"data.frame") %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH) %>% mutate(SampleYear = as.factor(SampleYear))
 # n_distinct(physeq_Afrohclr_st$BirdID)
# 
# ggplot(physeq_Afrohclr_st, aes(CL_LargeFROH)) + geom_histogram()
# physeq_Afrohclr_st %>% summarise(mean(CL_LargeFROH), median(CL_LargeFROH))
# 
 # permfroh2 <- how(nperm = 9999, blocks = physeq_Afrohclr_st$BirdID)
 # set.seed(888)
 # physeq_Afrohclrperm<- adonis2(physeq_Afrohclrmat ~ CL_LargeFROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=physeq_Afrohclr_st, permutations = permfroh2, method = "euclidean", by= "margin")
 # physeq_Afrohclrperm

#physeq_Afrohclrperm2<- adonis2(physeq_Afrohclrmat ~ CL_LargeFROH + I(CL_LargeFROH^2)+ SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=physeq_Afrohclr_st, permutations = permfroh2, method = "euclidean", by= "margin")
#physeq_Afrohclrperm2 #not sig

# intergenerational 16s alpha ----
physeq_Afroh2_int <- physeq_Afroh2_re %>% filter_sample_data(!is.na(Mother_FROH) & !is.na(Father_FROH) & !is.na(CL_LargeFROH))
physeq_Afrohrarefy_int <- rarefy_even_depth(physeq_Afroh2_int, rngseed=88,sample.size = 8000, replace=F )

physeq_Afrohpalpha_int <- alpha_estimate(physeq_Afrohrarefy_int)%>% mutate_at(vars(contains('Ase')), as.factor) %>% mutate(SampleYear = as.factor(SampleYear)) %>% mutate(cutage = pmin(SamplingAge,10)) %>% filter(!is.na(CL_LargeFROH)) %>% mutate(TQcorrected_scaled = case_when(is.na(TQcorrected_scaled) ~ 0, TRUE ~ TQcorrected_scaled))

n_distinct(physeq_Afrohpalpha_int$MotherID)
n_distinct(physeq_Afrohpalpha_int$FatherID)
n_distinct(physeq_Afrohpalpha_int$.sample)
n_distinct(physeq_Afrohpalpha_int$BirdID)

ggplot(physeq_Afrohpalpha_int, aes(x=Observed)) + geom_histogram()
physeqfrohobs_int <- glmer.nb(Observed ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + EPP + cutage + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled+ SampleYear + (1|BirdID) + (1|MotherID) + (1|FatherID) + (1|SocialFather), data=physeq_Afrohpalpha_int,nAGQ=0 )
summary(physeqfrohobs_int)
car::Anova(physeqfrohobs_int,type="III")
vif(physeqfrohobs_int)
simulateResiduals(physeqfrohobs_int, plot=T)
tbl_regression(physeqfrohobs_int, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
  modify_column_hide(column = conf.low) %>%
  modify_column_unhide(column = c(std.error,statistic)) %>%
  add_glance_table(include = nobs) 
r.squaredGLMM(physeqfrohobs_int)

physeqfrohshan_int <- lmer(Shannon ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + EPP + cutage + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled+ SampleYear + (1|BirdID) + (1|MotherID) + (1|FatherID) + (1|SocialFather), data=physeq_Afrohpalpha_int)
summary(physeqfrohshan_int)
vif(physeqfrohshan_int)
simulateResiduals(physeqfrohshan_int, plot=T)
tbl_regression(physeqfrohshan_int, intercept = T, estimate_fun = purrr::partial(style_ratio, digits = 3),pvalue_fun = purrr::partial(style_sigfig, digits = 3),tidy_fun = broom.mixed::tidy, show_single_row=c("season","SexEstimate")) %>%
  modify_column_hide(column = conf.low) %>%
  modify_column_unhide(column = c(std.error,statistic)) %>%
  add_glance_table(include = nobs) 
r.squaredGLMM(physeqfrohshan_int)

# intergenerational 16s beta ----
physeq_Afroh2_int <- physeq_Afroh2_re %>% filter_sample_data(!is.na(Mother_FROH) & !is.na(Father_FROH) & !is.na(CL_LargeFROH))

physeq_Afroh2_intcoremembs <- transform(physeq_Afroh2_int,"compositional") %>% core_members(.,detection = 0.000, prevalence = 0.05)
physeq_Afrohclr_int <- prune_taxa(physeq_Afroh2_intcoremembs, physeq_Afroh2_int) %>% transform(.,"clr")

physeq_Afrohclr_intmat <-vegan_otu(physeq_Afrohclr_int)
physeq_Afrohclr_int_st <- as(sample_data(physeq_Afrohclr_int),"data.frame") %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH, Mother_FROH,Father_FROH,Social_FROH,SocialFather,samefather,EPP) %>% mutate(SampleYear = as.factor(SampleYear), samefather = factor(samefather, levels = c("same","different","missing")))
n_distinct(physeq_Afrohclr_int_st$BirdID)

ggplot(physeq_Afrohclr_int_st, aes(CL_LargeFROH)) + geom_histogram()

permfroh2int <- how(nperm = 9999, blocks = physeq_Afrohclr_int_st$BirdID)
set.seed(888)
physeq_Afrohclr_int_perm<- adonis2(physeq_Afrohclr_intmat ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + EPP + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=physeq_Afrohclr_int_st, permutations = permfroh2int, method = "euclidean", by= "margin")
physeq_Afrohclr_int_perm

#physeq_Afrohclr_int_perm2 <- adonis2(physeq_Afrohclr_intmat ~ CL_LargeFROH*SexEstimate + Mother_FROH*SexEstimate + Father_FROH*SexEstimate + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=physeq_Afrohclr_int_st, permutations = permfroh2int, method = "euclidean", by= "margin")
#physeq_Afrohclr_int_perm2

#physeq_Afrohclr_int_perm3<- adonis2(physeq_Afrohclr_intmat ~ CL_LargeFROH + Mother_FROH + Father_FROH*samefather + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=physeq_Afrohclr_int_st, permutations = permfroh2int, method = "euclidean", by= "margin")
#physeq_Afrohclr_int_perm3

## EPP only ----
physeq_Afrohclr_int_EPP <- physeq_Afrohclr_int %>% filter_sample_data(EPP %in% "EPP")

physeq_Afrohclr_int_EPPmat <-vegan_otu(physeq_Afrohclr_int_EPP)
physeq_Afrohclr_int_EPP_st <- as(sample_data(physeq_Afrohclr_int_EPP),"data.frame") %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH, Mother_FROH,Father_FROH,Social_FROH,SocialFather,samefather,EPP) %>% mutate(SampleYear = as.factor(SampleYear), samefather = factor(samefather, levels = c("same","different","missing")))
n_distinct(physeq_Afrohclr_int_EPP_st$BirdID)

permfroh2intEPP <- how(nperm = 9999, blocks = physeq_Afrohclr_int_EPP_st$BirdID)
set.seed(888)
physeq_Afrohclr_int_EPP_perm<- adonis2(physeq_Afrohclr_int_EPPmat ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=physeq_Afrohclr_int_EPP_st, permutations = permfroh2intEPP, method = "euclidean", by= "margin")
physeq_Afrohclr_int_EPP_perm

# 16s trans aldex2 ----
physeq_Afrohno_re_int <- prune_taxa(physeq_Afroh2_intcoremembs, physeq_Afroh2_int) %>% filter_sample_data(!is.na(CL_LargeFROH))
physeq_Afrohno_re_inttax <- data.frame(tax_table(physeq_Afrohno_re_int)) %>% rownames_to_column("OTU")
# aldex2
physeq_Afrohno_reRcoremat_int <- round(data.frame(otu_table(physeq_Afrohno_re_int)))
physeq_Afrohno_recorest_int <- data.frame(sample_data(physeq_Afrohno_re_int))
mm16s_int <- model.matrix(~  CL_LargeFROH + Mother_FROH + Father_FROH +Social_FROH+ SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled, physeq_Afrohno_recorest_int) 
x.aldex16s_int <- ALDEx2::aldex(physeq_Afrohno_reRcoremat_int, mm16s_int, mc.samples=200, test="glm", effect=TRUE, include.sample.summary=FALSE, denom="all", verbose=FALSE, paired.test=FALSE, gamma=NULL)

x.aldex16sfroh_int <- x.aldex16s_int %>% dplyr::select(contains("FROH")) %>% rownames_to_column("OTU") %>% rename(ind_pval = CL_LargeFROH.pval, Mother_pval = Mother_FROH.pval, Father_pval = Father_FROH.pval, Social_pval = Social_FROH.pval) %>% merge(.,physeq_Afrohno_re_inttax, by = "OTU", all.x=T) 
glimpse(x.aldex16sfroh_int)
x.aldex16sfroh_intind <- x.aldex16sfroh_int %>% mutate(ind_colour = case_when(CL_LargeFROH.pval.padj < 0.05 ~ "sig", TRUE ~ "notsig"), ind_species = case_when(CL_LargeFROH.pval.padj < 0.05 ~ Family)) 

ind16saldexplot  <- ggplot(x.aldex16sfroh_intind, aes(x= CL_LargeFROH.Est,y=  -log(CL_LargeFROH.pval.padj),color=ind_colour, label=ind_species)) +
  geom_point(size =3) +
  geom_text_repel(size=3, colour="black") +
  ggtitle("")+
  xlab("Log fold change Individual FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("sig"="deepskyblue2","notsig"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldex16sfroh_intmother <- x.aldex16sfroh_int %>% mutate(mother_colour = case_when(Mother_FROH.pval.padj  < 0.05 ~ "sig", TRUE ~ "notsig"), mother_species = case_when(Mother_FROH.pval.padj < 0.05 ~ Family)) 

mother16saldexplot  <- ggplot(x.aldex16sfroh_intmother, aes(x= Mother_FROH.Est,y=  -log(Mother_FROH.pval.padj),color=mother_colour, label=mother_species)) +
  geom_point(size =3) +
  geom_text_repel(size=3, colour="black") +
  ggtitle("")+
  xlab("Log fold change Mother FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("sig"="deepskyblue2","notsig"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldex16sfroh_intFather <- x.aldex16sfroh_int %>% mutate(Father_colour = case_when(Father_FROH.pval.padj < 0.05 ~ "sig", TRUE ~ "notsig"), Father_species = case_when(Father_FROH.pval.padj < 0.05 ~ Family))

Father16saldexplot  <- ggplot(x.aldex16sfroh_intFather, aes(x= Father_FROH.Est,y=  -log(Father_FROH.pval.padj),color=Father_colour, label=Father_species)) +
  geom_point(size =3) +
  geom_text_repel(size=3, colour="black") +
  ggtitle("")+
  xlab("Log fold change Genetic Father FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("sig"="deepskyblue2","notsig"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))

x.aldex16sfroh_intsocFather <- x.aldex16sfroh_int %>% mutate(Social_colour = case_when(Social_FROH.pval.padj < 0.05 ~ "sig", TRUE ~ "notsig"), Social_species = case_when(Social_FROH.pval.padj < 0.05 ~ Family))

Social16saldexplot  <- ggplot(x.aldex16sfroh_intsocFather, aes(x= Social_FROH.Est,y=  -log(Social_FROH.pval.padj),color=Social_colour, label=Social_species)) +
  geom_point(size =3) +
  geom_text_repel(size=3, colour="black") +
  ggtitle("")+
  xlab("Log fold change Social Father FROH") +
  ylab("-log(padj)")+
  scale_color_manual("Direction",values = c("sig"="deepskyblue2","notsig"="seashell3")) +
  theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))


aldex16splot <- ggarrange(ind16saldexplot,mother16saldexplot,Father16saldexplot,Social16saldexplot, legend = "none", labels=c("A","B","C","D"), ncol = 4)

# aldex but with survival ASVs----
physeq_Afrohno_re_int_surv <- prune_taxa(SurvivalAncom_v7_allressig$taxon, physeq_Afroh2_int) %>% filter_sample_data(!is.na(CL_LargeFROH))
physeq_Afrohno_re_int_survtax <- data.frame(tax_table(physeq_Afrohno_re_int_surv)) %>% rownames_to_column("OTU")
physeq_Afrohno_re_int_surv_mat <- round(data.frame(otu_table(physeq_Afrohno_re_int_surv)))
physeq_Afrohno_re_int_surv_st <- data.frame(sample_data(physeq_Afrohno_re_int_surv))
mm16s_int_surv <- model.matrix(~  CL_LargeFROH + Mother_FROH + Father_FROH +Social_FROH+ SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled, physeq_Afrohno_re_int_surv_st) 
x.aldex16s_int_surv <- ALDEx2::aldex(physeq_Afrohno_re_int_surv_mat, mm16s_int_surv, mc.samples=200, test="glm", effect=TRUE, include.sample.summary=FALSE, denom="all", verbose=FALSE, paired.test=FALSE, gamma=NULL)

# #16s int beta core50%
# physeq_Afroh2_intcoremembs5 <- transform(physeq_Afroh2_int,"compositional") %>% core_members(.,detection = 0.0001, prevalence = 0.5)
# physeq_Afrohclr_int5 <- prune_taxa(physeq_Afroh2_intcoremembs5, physeq_Afroh2_int) %>% transform(.,"clr")
# 
# physeq_Afrohclr_intmat5 <-vegan_otu(physeq_Afrohclr_int5)
# physeq_Afrohclr_int_st5 <- as(sample_data(physeq_Afrohclr_int5),"data.frame") %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH, Mother_FROH,Father_FROH,SocialFather,samefather) %>% mutate(SampleYear = as.factor(SampleYear), samefather = factor(samefather, levels = c("same","different","missing")))
# n_distinct(physeq_Afrohclr_int_st5$BirdID)
# 
# permfroh2int5 <- how(nperm = 9999, blocks = physeq_Afrohclr_int_st5$BirdID)
# set.seed(888)
# physeq_Afrohclr_int_perm5<- adonis2(physeq_Afrohclr_intmat5 ~ CL_LargeFROH + Mother_FROH + Father_FROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=physeq_Afrohclr_int_st5, permutations = permfroh2int5, method = "euclidean", by= "margin")
# physeq_Afrohclr_int_perm5
# 
# 
# # social father ----
# physeq_Afroh2_intsoc <- physeq_Afroh2_int %>% filter_sample_data(samefather %in% "different") %>% filter_sample_data(!is.na(Mother_FROH) & !is.na(Father_FROH) & !is.na(CL_LargeFROH))
# 
# physeq_Afroh2_intsoccoremembs <- transform(physeq_Afroh2_intsoc,"compositional") %>% core_members(.,detection = 0.0000, prevalence = 0.05)
# physeq_Afrohclr_intsoc <- prune_taxa(physeq_Afroh2_intsoccoremembs, physeq_Afroh2_intsoc) %>% transform(.,"clr")
# 
# physeq_Afrohclr_intsocmat <-vegan_otu(physeq_Afrohclr_intsoc)
# physeq_Afrohclr_intsoc_st <- as(sample_data(physeq_Afrohclr_intsoc),"data.frame") %>% dplyr::select(SamplingAge,TerminalYear, season, SampleYear,SexEstimate, Timeinfridge_scaled,CatchTime_scaled,TQcorrected_scaled,BirdID,CL_LargeFROH, Mother_FROH,Father_FROH,SocialFather,Social_FROH) %>% mutate(SampleYear = as.factor(SampleYear), cutage = pmin(SamplingAge,12))
# n_distinct(physeq_Afrohclr_intsoc_st$BirdID)
# 
# permfroh2intsoc <- how(nperm = 9999, blocks = physeq_Afrohclr_intsoc_st$BirdID)
# set.seed(888)
# physeq_Afrohclr_intsoc_perm<- adonis2(physeq_Afrohclr_intsocmat ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled  , data=physeq_Afrohclr_intsoc_st, permutations = permfroh2intsoc, method = "euclidean", by= "margin")
# physeq_Afrohclr_intsoc_perm
# 
# physeq_Afrohclr_intsoc_perm2<- adonis2(physeq_Afrohclr_intsocmat ~ CL_LargeFROH + Mother_FROH*SexEstimate + Father_FROH + Social_FROH*SexEstimate + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled , data=physeq_Afrohclr_intsoc_st, permutations = permfroh2intsoc, method = "euclidean", by= "margin")
# physeq_Afrohclr_intsoc_perm2
# 
# 
# ggplot(physeq_Afrohclr_intsoc_st, aes(CL_LargeFROH,SamplingAge)) + geom_point()
# 
# # social alpha
# physeq_Afrohrarefy_intsoc <- rarefy_even_depth(physeq_Afroh2_intsoc, rngseed=88,sample.size = 8000, replace=F )
# 
# physeq_Afrohpalpha_intsoc <- alpha_estimate(physeq_Afrohrarefy_intsoc)%>% mutate_at(vars(contains('Ase')), as.factor) %>% mutate(SampleYear = as.factor(SampleYear)) %>% mutate(cutage = pmin(SamplingAge,10)) %>% filter(!is.na(CL_LargeFROH)) %>% mutate(TQcorrected_scaled = case_when(is.na(TQcorrected_scaled) ~ 0, TRUE ~ TQcorrected_scaled))
# 
# ggplot(physeq_Afrohpalpha_intsoc, aes(x=Observed)) + geom_histogram()
# physeqfrohobs_intsoc <- glmer.nb(Observed ~ CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + cutage + season + SexEstimate+ Timeinfridge_scaled + CatchTime_scaled+ SampleYear + (1|BirdID) + (1|MotherID) + (1|FatherID) + (1|SocialFather), data=physeq_Afrohpalpha_intsoc,nAGQ=0 )
# summary(physeqfrohobs_intsoc)
# 
# vif(physeqfrohobs_intsoc)
# 
# 
# # 16s social aldex2 ----
# physeq_Afrohclr_intsocno <- prune_taxa(physeq_Afroh2_intsoccoremembs, physeq_Afroh2_intsoc) %>% filter_sample_data(!is.na(CL_LargeFROH))
# physeq_Afrohno_re_inttaxsoc <- data.frame(tax_table(physeq_Afrohclr_intsocno)) %>% rownames_to_column("OTU")
# # aldex2
# physeq_Afrohclr_intsocnomat_int <- round(data.frame(otu_table(physeq_Afrohclr_intsocno)))
# physeq_Afrohclr_intsocnost_int <- data.frame(sample_data(physeq_Afrohclr_intsocno))
# mm16s_intsoc <- model.matrix(~  CL_LargeFROH + Mother_FROH + Father_FROH + Social_FROH + SamplingAge + SexEstimate + season + SampleYear+ Timeinfridge_scaled + CatchTime_scaled, physeq_Afrohclr_intsocnost_int) 
# x.aldex16s_intsoc <- ALDEx2::aldex(physeq_Afrohclr_intsocnomat_int, mm16s_intsoc, mc.samples=200, test="glm", effect=TRUE, include.sample.summary=FALSE, denom="all", verbose=FALSE, paired.test=FALSE, gamma=NULL)
# 
# x.aldex16sfroh_intsoc2 <- x.aldex16s_intsoc %>% dplyr::select(contains("FROH")) %>% rownames_to_column("OTU") %>% rename(ind_pval = CL_LargeFROH.pval, Mother_pval = Mother_FROH.pval, Father_pval = Father_FROH.pval, Social_pval=Social_FROH.pval) %>% merge(.,physeq_Afrohno_re_inttax, by = "OTU", all.x=T) 
# 
# x.aldex16s_intind <- x.aldex16s_intsoc %>% dplyr::select(contains("CL_Large")) %>% rownames_to_column("OTU") %>% rename(ind_pval = CL_LargeFROH.pval)%>% merge(.,physeq_Afrohno_re_inttax, by = "OTU", all.x=T) %>% mutate(mother_colour = case_when(ind_pval < 0.05 ~ "sig", TRUE ~ "notsig"), mother_species = case_when(ind_pval < 0.05 ~ Family)) 
# 
# ind16saldexplot  <- ggplot(x.aldex16s_intind, aes(x= CL_LargeFROH.Est,y=  -log(ind_pval),color=mother_colour, label=mother_species)) +
#   geom_point(size =3) +
#   geom_text_repel(size=3, colour="black") +
#   ggtitle("")+
#   xlab("Log fold change individual FROH") +
#   ylab("-log(p-value)")+
#   scale_color_manual("Direction",values = c("sig"="deepskyblue2","notsig"="seashell3")) +
#   theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))
# 
# x.aldex16sfroh_intmother <- x.aldex16sfroh_intsoc2 %>% mutate(mother_colour = case_when(Mother_pval < 0.05 ~ "sig", TRUE ~ "notsig"), mother_species = case_when(Mother_pval < 0.05 ~ Family)) 
# 
# mother16saldexplot  <- ggplot(x.aldex16sfroh_intmother, aes(x= Mother_FROH.Est,y=  -log(Mother_pval),color=mother_colour, label=mother_species)) +
#   geom_point(size =3) +
#   geom_text_repel(size=3, colour="black") +
#   ggtitle("")+
#   xlab("Log fold change Mother's FROH") +
#   ylab("-log(p-value)")+
#   scale_color_manual("Direction",values = c("sig"="deepskyblue2","notsig"="seashell3")) +
#   theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))
# 
# x.aldex16sfroh_intFather <- x.aldex16sfroh_intsoc2 %>% mutate(Father_colour = case_when(Father_pval < 0.05 ~ "sig", TRUE ~ "notsig"), Father_species = case_when(Father_pval < 0.05 ~ Family))
# 
# Father16saldexplot  <- ggplot(x.aldex16sfroh_intFather, aes(x= Father_FROH.Est,y=  -log(Father_pval),color=Father_colour, label=Father_species)) +
#   geom_point(size =3) +
#   geom_text_repel(size=3, colour="black") +
#   ggtitle("")+
#   xlab("Log fold change genetic Father's FROH") +
#   ylab("-log(p-value)")+
#   scale_color_manual("Direction",values = c("sig"="deepskyblue2","notsig"="seashell3")) +
#   theme_tufte(base_size = 15, base_family = "Arial")+ theme(axis.line = element_line(colour = "black", linetype=1),plot.title = element_text(hjust = 0.5))
# 
# ggarrange(ind16saldexplot,mother16saldexplot,Father16saldexplot, legend="bottom",nrow=1, ncol=3,labels=c("A","B","C"), common.legend = T)
