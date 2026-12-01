# Literature review and positioning: PS survey + opportunistic CS integration (revision, Dec 2026)

*Prepared 2026-11-30. Companion BibTeX: `references.bib` (142 entries, keys as cited below).*

**How references were verified.** Every reference was matched to a record on Crossref (DOI metadata), arXiv (API), or the publisher/repository page. "Verified: yes" means that record was confirmed (authors, year, title, venue, volume/pages, DOI). Content notes come from the abstracts unless marked **[full text]**: Gelfand & Shirota (2019) and Wang & Furrer (2021) were read in their arXiv versions. Years are the volume (print) year. Where Crossref gives an earlier online-first year, the note says so. Searches cover Crossref, OpenAlex, arXiv and the general web up to 2026-11-30. They can show that a paper exists, but not that no relevant paper exists. Grey literature such as theses may still be missing.

---

## 1. Executive summary

**Defensible gap.** Do not claim to be the first to use data integration to correct preferential sampling (PS). Fisheries models already anchor preferentially sampled commercial data with design-based surveys (Alglave et al. 2022; Rufener et al. 2021; Silva et al. 2025). Zhong et al. (2025) fuse domain-wide areal data with preferentially located points. Gelfand & Shirota (2019) state that "preferential sampling can enable a probabilistically coherent fusion" of presence/absence and presence-only data. What we did not find in the literature is the **reverse configuration**: the *standardized* survey is the preferential stream, and the domain-wide information comes from *biased* opportunistic records. Suggested wording:

> *Experts select areal survey units (polygons of heterogeneous size) for complete point-level census, preferentially with respect to the latent risk field ω1. The selection likelihood over all candidate units informs the PS parameter ζ only through ω1 at non-selected units, which the survey cannot identify. Opportunistic presence-only records cover these units. Once their own sampling effort is identified by an independent observer-location point pattern, they make ζ, and hence the risk-factor coefficients β, estimable. This requires a non-linear change of support (logit of the polygon mean of the inverse-logit field; Wang & Furrer 2021).*

The chain of identification is: effort point pattern → τ(s) → the CS points inform ω1 everywhere → ω1 at non-selected polygons → ζ. This answers Reviewer Comment 1. It must be shown, not asserted. One option is a formal argument: without data on ω1 at non-selected units, ζ is a coefficient on an unobserved covariate, an errors-in-variables problem with attenuation. The other is a new factorial simulation reporting the bias in ζ and β and the posterior sd of ζ against the volume of CS data and of effort data. The previous simulation (Model 4 biased under PS) does **not** support the thesis.

**Closest papers (details in §2.0).**
1. *Gelfand & Shirota 2019*: PS of PA sites plus PO fusion. PO enters as a covariate-like shared field, sites are continuous point locations, PO effort is crude, and there is no identifiability analysis. **Strongest competitor.**
2. *Zhong, Amaral & Moraga 2025*: PS point data fused with domain-wide areal data. Gaussian responses; the second source is unbiased.
3. *Alglave et al. 2022* (and Rufener 2021, Silva 2025, Pennino 2019): PS in opportunistic fishery data, with the survey as anchor. These are the reverse roles.
4. *Clare et al. 2025*: PS of several CS datastreams in integrated occupancy models. PS sits in the CS streams, not in the survey.
5. *Watson, Zidek & Shaddick 2019; Zidek et al. 2014*: selection from a finite set of candidate sites, with a single Gaussian data source. This is the analogue of our polygon selection.
6. *Conn et al. 2017; Fandos et al. 2021*: single-stream PS models in ecology, which Conn et al. report "can be unstable". This motivates the thesis.
7. *Wang & Furrer 2021*: inverse-link aggregation for non-linear change of support. We reuse it in a selection model, the reverse of disaggregation.
8. *Escamilla Molgora et al. 2022; Watson et al. 2021*: explicit or unknown CS effort in multi-source models. No PS of a survey.

**Risks.**
- (i) Reviewers who know Gelfand & Shirota 2019 or Zhong et al. 2025 will reject a claim to be first. Contrast the paper with them explicitly.
- (ii) Our 2023 arXiv preprint (2303.02088) is public, so the revision must clearly go beyond it.
- (iii) Without the new simulations the thesis is unsupported. Reviewers will also expect to see when integration does not help (Goldstein et al. 2026; Simmonds et al. 2020).
- (iv) The data are small (144 CS records) and ζω1 is spatially confounded with smooth covariates, so a prior-sensitivity analysis is mandatory (§2E).
- (v) Identifiability of the CS thinning (τ·ψ·δ) depends on stated assumptions: the observer pattern shares ω2, and visits are independent of ω1 given covariates (Mottier et al. 2026; Adjei et al. 2023).

---

## 2. Annotated bibliography

Format: **Key**: reference. DOI. *Verified.* Relevance and where to cite it (I = Introduction, M = Methods, D = Discussion).

### 2.0 Detailed comparison with the closest papers

| Paper | What they did | What our framework adds or does differently |
|---|---|---|
| **Gelfand & Shirota 2019**, *Ecol. Monogr.* [full text] | PA site locations are an LGCP, and the shared field η_PA enters the PA presence surface (PS). Fusion with PO happens by entering the PO intensity field δ_PO·η_PO(s) into the PA surface, with a separate LGCP for PO. Fitted by MCMC with NNGP. PO effort is crude (T=1 in cells with any record). δ_PA was not significant in the fused model. There is no identifiability analysis. | (i) Selection is a Bernoulli draw over a finite set of areal units with complete census, not continuous point locations. (ii) Both streams are thinned realizations of the same LGCP (generative, in their own spirit), with no "PO field as covariate". (iii) Explicit effort process from observer locations. (iv) The focus is on estimability of ζ through CS. **This is the strongest competitor; cite it prominently.** |
| **Zhong, Amaral & Moraga 2025**, *JRSS A* | Bayesian melding of preferentially located point data with domain-wide areal (satellite) data. Shared GRF, INLA-SPDE. | Same "domain-wide second source" logic, but with Gaussian responses and an unbiased second source. Ours uses point-process likelihoods, a second source that is itself biased (thinning plus effort), and areal selection. |
| **Alglave et al. 2022**, *ICES JMS* (also Rufener et al. 2021; Silva et al. 2025; Paradinas et al. 2023; Pennino et al. 2019) | Integrate scientific surveys with commercial catch data. PS is modelled in the commercial (opportunistic) data, and the survey adds information where fishing intensity is low. | Reverse roles: our structured survey is the preferential stream and the opportunistic data carry the correction. |
| **Clare et al. 2025**, *Divers. Distrib.* | PS in multi-species or integrated occupancy models. Several citizen-science datastreams are each preferential to varying degrees. Spatial latent variables approximate the covariance between inclusion probability and occurrence. Framed as "triage". | Closest in ISDM spirit. They place PS in the CS streams and use occupancy data. Ours places PS in the census survey, uses point processes and areal selection units, and models CS effort explicitly. |
| **Watson, Zidek & Shaddick 2019**, *AoAS*; **Zidek et al. 2014**, *AoAS* | Site selection from a finite population of candidate sites, sharing random effects with the environmental process. INLA. | Analogue of our polygon-selection model, but for a single data source with Gaussian responses. No second stream informs the field at unselected sites. |
| **Conn, Thorson & Johnson 2017**, *MEE* | Joint model of counts and sampling locations. Finds PS models "can be unstable". Model-based triage. | Motivates our thesis: single-stream PS models are weakly identified. We show how a second stream stabilizes them. |
| **Fandos et al. 2021**, *Ecosphere* | PS ("surveying better sites") inside a dynamic multistate occupancy model for a monitoring scheme. | PS in a structured scheme, but a single stream and a temporal model. |
| **Wang & Furrer 2021**, *CSDA* [full text]; Moraga et al. 2017; Pacifici et al. 2019 | Process-based fusion of point, areal and geostatistical data. For non-linear links, aggregation on the inverse-link scale (their Eq. 3) to avoid ecological bias. | We use this aggregation inside a *selection* model (the areal outcome is "selected or not", while the point outcome is censused within the selected units), which is the reverse of disaggregation regression. |

Other papers to cite near these:
- Watson et al. (2021, *AoAS*): joint point process for several datasets with unknown observer effort.
- Escamilla Molgora et al. (2022, *J. Biogeogr.*): PO with an explicit sampling-effort process.
- Figueira et al. (2025, *EES*): combining preferential and design-based samples.
- Kim et al. (2026, arXiv): PS defined at the areal level for citizen sensors.

### A. Preferential sampling (PS)

**A1. Foundations (geostatistics, environmental networks)**
- **Diggle2010Preferential**: Diggle, Menezes & Su (2010). Geostatistical inference under preferential sampling. *JRSS C* 59(2):191–232. doi:10.1111/j.1467-9876.2009.00701.x. *Yes.* The original shared-field PS model. Cite in I and M as the origin of ζω1 in the selection model.
- **Pati2011Informative**: Pati, Reich & Dunson (2011). *Biometrika* 98(1):35–48. doi:10.1093/biomet/asq067. *Yes.* LGCP for locations; proves the posterior is proper under an improper prior on the PS parameter (the data are informative). Cite in M/D when discussing estimability of ζ.
- **Gelfand2012Effect**: Gelfand, Sahu & Holland (2012). *Environmetrics* 23(7):565–578. doi:10.1002/env.2169. *Yes.* PS matters mainly for prediction surfaces. Cite in I.
- **Shaddick2014CaseStudy**: Shaddick & Zidek (2014). *Spatial Statistics* 9:51–65. doi:10.1016/j.spasta.2014.03.008. *Yes.* Example of PS in an air-pollution network. Background (I).
- **Zidek2014Reducing**: Zidek, Shaddick & Taylor (2014). *AoAS* 8(3):1640–1670. doi:10.1214/14-AOAS745. *Yes.* Site selection from a finite set of candidates, modelled as a selection process. Cite as an analogue of polygon selection (M).
- **Ferreira2015Optimal**: Ferreira & Gamerman (2015). *Bayesian Analysis* 10(3):711–735. doi:10.1214/15-BA944. *Yes.* Design under PS. Optional (D: future survey design).
- **Dinsdale2019Methods**: Dinsdale & Salibián-Barrera (2019). *JRSS C* 68(1):181–198. doi:10.1111/rssc.12286. *Yes* (Crossref online 2018). Monte Carlo likelihood approximations for PS can be poor. Supports the use of Laplace/INLA (M).
- **Watson2019General**: Watson, Zidek & Shaddick (2019). *AoAS* 13(4):2662–2700. doi:10.1214/19-AOAS1288. *Yes.* General site-selection framework over a population of candidate locations, with shared random effects and R-INLA. **Closest analogue of our areal selection model** (M).
- **Diggle2019Geostatistics**: Diggle & Giorgi (2019). *Model-based Geostatistics for Global Public Health*. CRC. doi:10.1201/9781315188492. *Yes.* Contains a chapter on PS. Textbook citation (I).
- **Banerjee2025Hierarchical** and **Banerjee2025FusionChapter**: Banerjee, Gelfand & Carlin (2025). *Hierarchical Modeling and Analysis for Spatial Data*, 3rd ed. doi:10.1201/9781003401728. The chapter "Spatial data fusion (and preferential sampling)", pp. 549–579, is doi:10.1201/9781003401728-16. *Yes.* Up-to-date textbook treatment that links fusion and PS. Cite in I. The draft's "Banerjee et al. (2015)" is the 2nd edition, **Banerjee2014Hierarchical**: Banerjee, Carlin & Gelfand (2014), CRC, doi:10.1201/b17115. *Yes.*

**A2. PS in ecology**
- **Conn2017Confronting**: Conn, Thorson & Johnson (2017). *MEE* 8(11):1535–1546. doi:10.1111/2041-210X.12803. *Yes.* Joint count–location model. PS biases abundance but not slopes, and such models "can be unstable". Cite in I to motivate the identifiability problem.
- **Pennino2019Accounting**: Pennino et al. (2019). *Ecol. Evol.* 9(1):653–663. doi:10.1002/ece3.4789. *Yes* (online 2018). Marked point pattern PS model with INLA, fishery data. Cite in I.
- **Gelfand2019Preferential**: Gelfand & Shirota (2019). *Ecol. Monogr.* 89(3):e01372. doi:10.1002/ecm.1372. *Yes* [full text, arXiv:1809.01322]. See §2.0. **Main competitor.** Cite in I, M and D.
- **Fandos2021Multistate**: Fandós, Kéry, Cano-Alonso, Carbonell & Tellería (2021). *Ecosphere* 12(4):e03469. doi:10.1002/ecs2.3469. *Yes.* PS in a structured monitoring scheme (occupancy). Cite in I as evidence that structured schemes are also preferential.
- **Clare2025Volunteers**: Clare, Zuckerberg, Nunes, Strange, Hatfield & Gratton (2025). *Divers. Distrib.* 31(5):e70034. doi:10.1111/ddi.70034. *Yes.* Multivariate PS triage in integrated or multi-species occupancy models. Several CS datastreams are each preferential, and volunteers sampled where an endangered bumble bee occurs. **Competitor**; cite in I and D.
- **Watson2021Utilization**: Watson, Joy, Tollit, Thornton & Auger-Méthé (2021). *AoAS* 15(4):1872–1896. doi:10.1214/21-AOAS1472. *Yes.* Joint marked spatio-temporal point process combining datasets with unknown observer effort, with a causal DAG stating the assumptions for effort control. Cite in M (effort) and D.

**A3. PS together with data integration (fisheries and other fields)**
- **Alglave2022Combining**: Alglave, Rivot, Etienne, Woillez, Thorson & Vermard (2022). *ICES J. Mar. Sci.* 79(4):1133–1149. doi:10.1093/icesjms/fsac032. *Yes.* Survey plus commercial data with PS in the commercial data. The survey informs areas with low fishing effort. **Reverse configuration.** Cite in I and D.
- **Alglave2023Spawning**: Alglave et al. (2023). *Can. J. Fish. Aquat. Sci.* 80(5):808–824. doi:10.1139/cjfas-2022-0110. *Yes.* Follow-up that combines declarations with a survey (change of support). Optional.
- **Rufener2021Bridging**: Rufener, Kristensen, Nielsen & Bastardie (2021). *Ecol. Appl.* 31(8):e02453. doi:10.1002/eap.2453. *Yes.* Integrated survey and commercial SDM that filters the bias of each source. Cite in I.
- **Gruss2019Developing**: Grüss & Thorson (2019). *ICES J. Mar. Sci.* 76(6):1748–1761. doi:10.1093/icesjms/fsz075. *Yes.* Multiple data types in spatio-temporal models. Optional.
- **Paradinas2023Combining**: Paradinas, Illian, Alonso-Fernández, Pennino & Smout (2023). *ICES J. Mar. Sci.* 80(10):2579–2590. doi:10.1093/icesjms/fsad069. *Yes.* ISDM for fishery-independent and fishery-dependent data with INLA. Optional.
- **Silva2025Joint**: Silva, Menezes, Araújo, Rosa, Moreno, Silva & Garrido (2025). *Spatial Statistics* 70:100930. doi:10.1016/j.spasta.2025.100930. *Yes.* Zero-inflated joint model with PS in the fishery-dependent data. Reports that PS parameters are estimated well when two sources are combined. Cite in I and D as the nearest recent paper in *Spatial Statistics*.
- **Zhong2025Fusion**: Zhong, Amaral & Moraga (2025). *JRSS A* 188(1):140–157. doi:10.1093/jrsssa/qnae058. *Yes* (online 2024; arXiv:2309.03316). See §2.0. **Competitor**; cite in I and D.
- **EscamillaMolgora2022Joint**: Escamilla Molgora, Sedda, Diggle & Atkinson (2022). *J. Biogeogr.* 49(6):1176–1192. doi:10.1111/jbi.14365. *Yes.* PO SDM with a bivariate ecological process and an explicit sampling-effort process informed by accumulated surveys. Cite in M (effort).
- **Figueira2025Sequential**: Figueira, Conesa, López-Quílez & Paradinas (2025). *Environ. Ecol. Stat.* 32(2):495–521. doi:10.1007/s10651-025-00653-x. *Yes.* Sequential consensus inference for combining datasets, including a "preferential" model with shared components. Optional (D: computation).
- **Kim2026UrbanHeat**: Kim, Calhoun, Bergin & Carlson (2026). arXiv:2611.03659. *Yes (preprint).* Places PS at the areal (census-unit) level for citizen sensors. Optional (M: areal PS).

**A4. Recent PS methods (2022–2026)**
- **Shirota2022Bivariate**: Shirota & Gelfand (2022). *Spatial Statistics* 51:100674. doi:10.1016/j.spasta.2022.100674. *Yes.* PS for bivariate responses observed at different location sets. Optional.
- **Amaral2024Spatially**: Amaral, Krainski, Zhong & Moraga (2024). *JABES* 29(4):766–792. doi:10.1007/s13253-023-00571-0. *Yes* (online 2023). PS degree that varies over space, fitted with INLA-SPDE. Cite in D (ζ could vary in space).
- **daSilva2026Exact**: da Silva & Gamerman (2026). *Bayesian Analysis* 21(1):45–73. doi:10.1214/24-BA1460. *Yes.* Exact Bayesian inference under PS. Optional (D: approximations).
- **Qiang2026Accounting**: Qiang & Craigmile (2026). *Environmetrics* 37(2):e70081. doi:10.1002/env.70081. *Yes.* Extends location models beyond the LGCP and offers cheaper adjustments. Optional.
- **Hsiao2026Inverse**: Hsiao & Waller (2026). *JABES*, online first. doi:10.1007/s13253-026-00730-z. *Yes.* Two-stage inverse sampling-intensity weighting; robust to misspecification of the design. Cite in D as an alternative.
- **Watson2021Perceptron**: Watson (2021). *Spatial Statistics* 43:100500. doi:10.1016/j.spasta.2021.100500. *Yes.* PS detection. Optional (D: diagnostics). Related preprint: **Watson2020MonteCarlo**, arXiv:2003.01319, a Monte Carlo test for PS (no journal version found).
- **Kanetaka2026Retail**: Kanetaka & Shirota (2026). arXiv:2607.14860. *Yes (preprint).* LGCP plus probit with a loading parameter. With weak PS, models with and without PS are indistinguishable. Optional (D: weak identifiability).

### B. Change of support, areal selection with point outcomes
- **Gelfand2001Change**: Gelfand, Zhu & Carlin (2001). *Biostatistics* 2(1):31–45. doi:10.1093/biostatistics/2.1.31. *Yes* (Crossref lists only the first author; the full list was confirmed on OpenAlex). Change of support for block averages. Cite in M.
- **Greenland1992Divergent**: Greenland (1992). *Stat. Med.* 11(9):1209–1223. doi:10.1002/sim.4780110907. *Yes.* Ecological bias. Cite in M next to the aggregation formula.
- **Wang2021Combining**: Wang & Furrer (2021). *CSDA* 161:107240. doi:10.1016/j.csda.2021.107240. *Yes* [full text, arXiv:1906.00364]. Their Eq. (3) applies the inverse link first and then aggregates, and cites Greenland (1992). **The draft cites "Wang et al. (2021)": correct this to "Wang and Furrer (2021)", since the paper has two authors.** Cite in M.
- **Wang2018Generalized**: Wang, Puhan & Furrer (2018). *Spatial Statistics* 23:72–90. doi:10.1016/j.spasta.2017.11.006. *Yes.* Generalized fusion of point and areal data. Cite in M.
- **Moraga2017Geostatistical**: Moraga, Cramb, Mengersen & Pagano (2017). *Spatial Statistics* 21:27–41. doi:10.1016/j.spasta.2017.04.006. *Yes.* Point plus area data with INLA-SPDE and linear areal averaging. Cite in M.
- **Roksvag2020Annual**: Roksvåg, Steinsland & Engeland (2020). *HESS* 24(8):4109–4133. doi:10.5194/hess-24-4109-2020. *Yes.* Areal (catchment) plus point data with two fields in INLA; precedent from the same group. Cite in M.
- **Li2012LGCPAggregated**: Li, Brown, Gesink & Rue (2012). *SMMR* 21(5):479–507. doi:10.1177/0962280212446326. *Yes.* LGCP with aggregated counts. Optional.
- **Johnson2019Discrete**: Johnson, Diggle & Giorgi (2019). *Stat. Med.* 38(24):4871–4887. doi:10.1002/sim.8339. *Yes.* Discrete approximation of an LGCP for aggregated counts. Optional.
- **Nandi2023Disaggregation**: Nandi, Lucas, Arambepola, Gething & Weiss (2023). *J. Stat. Softw.* 106(11). doi:10.18637/jss.v106.i11. *Yes.* Disaggregation regression (areal outcome, fine-scale field). Cite to contrast with our design, which has areal selection and point outcomes (M).
- **Pacifici2019Misaligned**: Pacifici, Reich, Miller & Pease (2019). *Ecology* 100(6):e02709. doi:10.1002/ecy.2709. *Yes.* Spatial misalignment in ISDMs. Cite in M.
- **Mourguiart2024AreaToPoint**: Mourguiart et al. (2024). *Ecography* 2024(5):e07104. doi:10.1111/ecog.07104. *Yes.* Area-to-point misalignment in SDMs. Optional.

### C. Integrated species distribution models (ISDMs) and data integration
- **Fithian2015Bias**: Fithian, Elith, Hastie & Keith (2015). *MEE* 6(4):424–438. doi:10.1111/2041-210X.12242. *Yes* (online 2014). PA data correct the bias in PO data when the bias is shared across species. Cite in I, as the opposite direction to our correction.
- **Koshkina2017Integrated**: Koshkina et al. (2017). *MEE* 8(4):420–430. doi:10.1111/2041-210X.12738. *Yes.* IPP integrating presence-background and occupancy data. Cite in I.
- **Pacifici2017Integrating**: Pacifici, Reich, Miller, Gardner, Stauffer, Singh, McKerrow & Collazo (2017). *Ecology* 98(3):840–850. doi:10.1002/ecy.1710. *Yes.* Compares shared, correlated and covariate fusion approaches. Cite in I.
- **Fletcher2019Practical**: Fletcher et al. (2019). *Ecology* 100(6):e02710. doi:10.1002/ecy.2710. *Yes.* Practical guide to combining data. Cite in I.
- **Miller2019Recent**: Miller, Pacifici, Sanderlin & Reich (2019). *MEE* 10(1):22–37. doi:10.1111/2041-210X.13110. *Yes.* Review. Cite in I.
- **Isaac2020Data**: Isaac et al. (2020). *TREE* 35(1):56–67. doi:10.1016/j.tree.2019.08.006. *Yes.* Review. Cite in I.
- **Simmonds2020More**: Simmonds, Jarvis, Henrys, Isaac & O'Hara (2020). *Ecography* 43(10):1413–1422. doi:10.1111/ecog.05146. *Yes.* More data is not always better. Cite in D when discussing when integration helps.
- **Robinson2020Integrating**: Robinson et al. (2020). *Divers. Distrib.* 26(8):976–986. doi:10.1111/ddi.13068. *Yes.* eBird plus expert surveys. Optional.
- **AhmadSuhaimi2021Integrated**: Ahmad Suhaimi, Blair & Jarvis (2021). *Divers. Distrib.* 27(6):1066–1075. doi:10.1111/ddi.13255. *Yes.* Compares ISDM approaches under different data-quality scenarios. Optional.
- **Zipkin2021Addressing**: Zipkin et al. (2021). *Front. Ecol. Environ.* 19(1):30–38. doi:10.1002/fee.2290. *Yes.* Integration challenges across scales. Cite in I.
- **Martino2021Dolphins**: Martino et al. (2021). *Ecography* 44(10):1533–1543. doi:10.1111/ecog.05843. *Yes.* Several thinned PO streams (including social media) in one LGCP, fitted with inlabru. **Close in implementation**; cite in M.
- **Strebel2022Spatiotemporal**: Strebel, Kéry, Guélat & Sattler (2022). *J. Biogeogr.* 49(3):563–575. doi:10.1111/jbi.14335. *Yes.* Integrated abundance model from atlas data. Optional.
- **Doser2022spOccupancy**: Doser, Finley, Kéry & Zipkin (2022). *MEE* 13(8):1670–1678. doi:10.1111/2041-210X.13897. *Yes.* Integrated occupancy software. Optional.
- **Zipkin2023Integrated**: Zipkin, Doser, Davis, Leuenberger, Ayebare & Davis (2023). *J. Anim. Ecol.* 92(12):2248–2262. doi:10.1111/1365-2656.14012. *Yes.* Integrated community models. Cite in I.
- **Mostert2023PointedSDMs**: Mostert & O'Hara (2023). *MEE* 14(5):1200–1207. doi:10.1111/2041-210X.14091. *Yes.* inlabru-based ISDM package. Cite in M.
- **Adjei2023PointProcess**: Adjei, Mostert, Sicacha-Parada, Skarstein & O'Hara (2023). arXiv:2311.06755. *Yes (preprint). No journal version found.* Point process framework for integrated biodiversity data. Cite in M.
- **Adjei2023Structural**: Adjei, Sicacha-Parada, Steinsland & O'Hara (2023). *A structural model for the process of collecting biodiversity data.* Authorea preprint. doi:10.22541/au.169843047.75301732/v1. *Yes (preprint).* Hierarchical bias decomposition with an identifiability discussion. Check which Adjei 2023 the draft means (see §3).
- **Dovers2024Fast**: Dovers, Popovic & Warton (2024). *MEE* 15(1):191–203. doi:10.1111/2041-210X.14252. *Yes* (online 2023). Fast ISDM fitting with a shared latent field. Optional.
- **Twining2024Integrating**: Twining et al. (2024). *J. Appl. Ecol.* 61(6):1441–1459. doi:10.1111/1365-2664.14633. *Yes.* PO plus detection/non-detection data. Uses the density of all records as a proxy for effort (the "magic covariate"). Cite in I and M (effort).
- **Makinen2024Integrated**: Mäkinen, Merow & Jetz (2024). *Global Ecol. Biogeogr.* 33(3):356–370. doi:10.1111/geb.13792. *Yes* (online 2023). ISDMs for sampling bias. Cite in I.
- **Kery2024Integrated**: Kéry, Royle, Hallman, Robinson, Strebel & Kellner (2024). *Ecology* 105(5):e4292. doi:10.1002/ecy.4292. *Yes.* Integrated distance sampling. Optional; a possible intended "Kéry et al." (see §3).
- **Mostert2025intSDM**: Mostert, Bjørkås, Bruls, Koch, Martin & Perrin (2025). *Ecol. Evol.* 15(3):e71029. doi:10.1002/ece3.71029. *Yes.* ISDM workflow package. Cite in M.
- **Hostetler2025Challenges**: Hostetler et al. (2025). *MEE* 16(2):362–376. doi:10.1111/2041-210X.14467. *Yes.* Data-integration challenges (migratory connectivity). Cite in I.
- **Bowler2025Treating**: Bowler, Boyd, Callaghan, Robinson, Isaac & Pocock (2025). *Biol. Rev.* 100(1):50–67. doi:10.1111/brv.13127. *Yes* (online 2024). Treats biodiversity-data biases as a missing-data problem; review. Cite in I.
- **deOliveiraJunior2025adm**: de Oliveira Junior & Velazco (2025). *MEE* 16(7):1404–1412. doi:10.1111/2041-210X.70074. *Yes.* `adm` package for abundance-based SDMs. Cite in I (abundance vs. occurrence).
- **Goldstein2026Should**: Goldstein, Doser, Pease & Pacifici (2026). *J. Anim. Ecol.* 95(4):591–604. doi:10.1111/1365-2656.70210. *Yes.* Decision framework for when integration helps; concordance tests fail to discriminate. **Directly relevant to Reviewer Comment 4.** Cite in I and D, and use it to frame the simulation.
- **Makinen2026Hummingbird**: Mäkinen, Cohen & Jetz (2026). *Divers. Distrib.* 32(3):e70157. doi:10.1111/ddi.70157. *Yes.* Integration helps data-deficient species. Cite in I.
- **Perrin2026Workflow**: Perrin et al. (2026). *J. Biogeogr.* 53(9):e70357. doi:10.1111/jbi.70357. *Yes.* Norwegian ISDM workflow. Optional.
- **Whetten2026RLearner**: Whetten et al. (2026). *Environmetrics* e70116. doi:10.1002/env.70116. *Yes.* Integrates BBS and eBird with coverage weights. Optional (D).
- **Waldock2022Quantitative**: Waldock et al. (2022). *Ecography* 2022(1):e05694. doi:10.1111/ecog.05694. *Yes* (online 2021). Review of abundance-based SDMs. Cite in I.
- **Johnston2015Abundance**: Johnston et al. (2015). *Ecol. Appl.* 25(7):1749–1756. doi:10.1890/14-1826.1. *Yes.* Abundance-based models improve conservation prioritization. Cite in I.
- **Green2007Statistical**: Green & Plotkin (2007). *Ecol. Lett.* 10(11):1037–1045. doi:10.1111/j.1461-0248.2007.01101.x. *Yes.* Sampling theory for abundances. Cite in I.
- **Williams2000Persistence**: Williams & Araújo (2000). *Proc. R. Soc. B* 267(1456):1959–1966. doi:10.1098/rspb.2000.1236. *Yes* (Crossref misspells "Araéjo"; corrected in the .bib). Cite in I.
- **Johnston2023Outstanding**: Johnston, Matechou & Dennis (2023). *MEE* 14(1):103–116. doi:10.1111/2041-210X.13834. *Yes* (online 2022). Challenges for citizen-science monitoring. Cite in I.

### D. Citizen-science sampling effort and thinned point processes
- **Phillips2009Sample**: Phillips et al. (2009). *Ecol. Appl.* 19(1):181–197. doi:10.1890/07-2153.1. *Yes.* Target-group background. Cite in M.
- **Boakes2010Distorted**: Boakes et al. (2010). *PLoS Biol.* 8(6):e1000385. doi:10.1371/journal.pbio.1000385. *Yes.* Biases in occurrence data. Cite in I.
- **Warton2010Poisson**: Warton & Shepherd (2010). *AoAS* 4(3):1383–1402. doi:10.1214/10-AOAS331. *Yes.* Point-process view of PO data. Cite in M.
- **Chakraborty2011Point**: Chakraborty, Gelfand, Wilson, Latimer & Silander (2011). *JRSS C* 60(5):757–776. doi:10.1111/j.1467-9876.2011.00769.x. *Yes.* Degraded PO data (availability × effort). Cite in M as the origin of the thinning decomposition.
- **Fithian2013Finite**: Fithian & Hastie (2013). *AoAS* 7(4):1917–1939. doi:10.1214/13-AOAS667. *Yes.* Cite in M.
- **Warton2013Observer**: Warton, Renner & Ramp (2013). *PLoS ONE* 8(11):e79168. doi:10.1371/journal.pone.0079168. *Yes.* Model-based control of observer bias. Cite in M.
- **Dorazio2014Accounting**: Dorazio (2014). *Global Ecol. Biogeogr.* 23(12):1472–1484. doi:10.1111/geb.12216. *Yes.* PO plus survey data with detection. Cite in I and M.
- **Isaac2015Bias**: Isaac & Pocock (2015). *Biol. J. Linn. Soc.* 115(3):522–531. doi:10.1111/bij.12532. *Yes.* Cite in I.
- **Renner2015Point**: Renner et al. (2015). *MEE* 6(4):366–379. doi:10.1111/2041-210X.12352. *Yes.* Cite in M.
- **Giraud2016Capitalizing**: Giraud, Calenge, Coron & Julliard (2016). *Biometrics* 72(2):649–658. doi:10.1111/biom.12431. *Yes* (online 2015). Effort estimated jointly across species from opportunistic data. Cite in M (effort).
- **Coron2018Bayesian**: Coron, Calenge, Giraud & Julliard (2018). *Environ. Ecol. Stat.* 25(1):71–93. doi:10.1007/s10651-018-0398-2. *Yes.* Optional.
- **Yuan2017Point**: Yuan et al. (2017). *AoAS* 11(4):2270–2297. doi:10.1214/17-AOAS1078. *Yes.* Observer effort as explicit survey geometry in an LGCP with inlabru. Cite in M.
- **Monsarrat2019Accessibility**: Monsarrat, Boshoff & Kerley (2019). *Ecography* 42(1):125–136. doi:10.1111/ecog.03944. *Yes* (online 2018). Accessibility as a bias proxy. Cite in M.
- **Kelling2019Semistructured**: Kelling et al. (2019). *BioScience* 69(3):170–179. doi:10.1093/biosci/biz010. *Yes.* Recording effort in CS. Cite in D.
- **Botella2021Jointly**: Botella, Joly, Bonnet, Munoz & Monestiez (2021). *MEE* 12(5):933–945. doi:10.1111/2041-210X.13565. *Yes.* Joint estimation of effort and suitability from multi-species PO data. Cite in M.
- **SicachaParada2021Accounting**: Sicacha-Parada, Steinsland, Cretois & Borgelt (2021). *Spatial Statistics* 42:100446. doi:10.1016/j.spasta.2020.100446. *Yes* (online 2020). Accessibility-driven effort in an LGCP. Own precedent (M).
- **Johnston2021Analytical**: Johnston et al. (2021). *Divers. Distrib.* 27(7):1265–1277. doi:10.1111/ddi.13271. *Yes.* Effort covariates for eBird. Optional.
- **Hughes2021Sampling**: Hughes et al. (2021). *Ecography* 44(9):1259–1269. doi:10.1111/ecog.05926. *Yes.* Global sampling biases. Cite in I.
- **SicachaParada2022Spatial**: Sicacha-Parada et al. (2022). *JABES* 27(3):562–591. doi:10.1007/s13253-022-00498-y. *Yes.* Source of the bird-abundance covariate. Cite in M.
- **Mottier2026Identifiability**: Mottier, Lang, Nicolas & Gimenez (2026). arXiv:2610.29365. *Yes (preprint).* Structural identifiability of a thinned PPP with a log intensity and a logit observation probability, given spatial variation in the observation probability. Supports the τψδ identifiability argument (M).

On using observer or visit locations as an explicit effort point pattern: we found no published paper that models observer locations as a separate LGCP sharing a field with the CS thinning, as in our framework. The nearest relatives are effort-process models (Escamilla Molgora 2022; Botella 2021; Giraud 2016), survey-geometry effort (Yuan 2017), the record-density "magic covariate" (Twining 2024), and Watson et al. (2021). This component is partly novel, but it is secondary to the PS thesis.

### E. Inference, INLA/inlabru, priors and sensitivity
- **Rue2009Approximate**: Rue, Martino & Chopin (2009). *JRSS B* 71(2):319–392. doi:10.1111/j.1467-9868.2008.00700.x. *Yes.*
- **Lindgren2011Explicit**: Lindgren, Rue & Lindström (2011). *JRSS B* 73(4):423–498. doi:10.1111/j.1467-9868.2011.00777.x. *Yes.*
- **Simpson2016Going**: Simpson, Illian, Lindgren, Sørbye & Rue (2016). *Biometrika* 103(1):49–70. doi:10.1093/biomet/asv064. *Yes.* LGCP likelihood on a mesh.
- **Bachl2019inlabru**: Bachl, Lindgren, Borchers & Illian (2019). *MEE* 10(6):760–766. doi:10.1111/2041-210X.13168. *Yes.*
- **Lindgren2024inlabru**: Lindgren, Bachl, Illian, Suen, Rue & Seaton (2024). *inlabru: software for fitting latent Gaussian models with non-linear predictors.* arXiv:2407.00791. *Yes (preprint). No journal version found.* Iterated linearization. Cite in M in place of the vignette URL.
- **Krainski2018Advanced**: Krainski et al. (2018). CRC. doi:10.1201/9780429031892. *Yes.*
- **GomezRubio2020Bayesian**: Gómez-Rubio (2020). *Bayesian Inference with INLA.* CRC. doi:10.1201/9781315175584. *Yes.*
- **VanNiekerk2023New**: Van Niekerk, Krainski, Rustand & Rue (2023). *CSDA* 181:107692. doi:10.1016/j.csda.2023.107692. *Yes.* The modern INLA approach. Cite in M if the INLA version is relevant.
- **Simpson2017Penalising**: Simpson, Rue, Riebler, Martins & Sørbye (2017). *Stat. Sci.* 32(1):1–28. doi:10.1214/16-STS576. *Yes.* PC priors. Use it to justify the priors on ζ and on random-effect sd's (Reviewer Comment 3).
- **Fuglstad2019Constructing**: Fuglstad, Simpson, Lindgren & Rue (2019). *JASA* 114(525):445–452. doi:10.1080/01621459.2017.1415907. *Yes* (online 2018). PC priors for Matérn range and sd. Cite in M.
- **Roos2011Sensitivity**: Roos & Held (2011). *Bayesian Analysis* 6(2):259–278. doi:10.1214/11-BA609. *Yes.* Prior sensitivity in binary GLMMs with INLA. Cite in M (sensitivity).
- **Roos2015Sensitivity**: Roos, Martins, Held & Rue (2015). *Bayesian Analysis* 10(2):321–349. doi:10.1214/14-BA909. *Yes.* Formal sensitivity measure for hierarchical models (INLA). **Use this for the prior sensitivity analysis.**
- **Kallioinen2024Detecting**: Kallioinen, Paananen, Bürkner & Vehtari (2024). *Stat. Comput.* 34(1):57. doi:10.1007/s11222-023-10366-5. *Yes* (online 2023). Power-scaling sensitivity. It is MCMC-oriented, so with INLA either refit under scaled priors or cite the idea only.

### F. Application: bird mortality at powerlines
**Reviews and magnitude**
- **Bevanger1998Biological**: Bevanger (1998). *Biol. Conserv.* 86(1):67–76. doi:10.1016/S0006-3207(97)00176-6. *Yes.*
- **Drewitt2008Collision**: Drewitt & Langston (2008). *Ann. NY Acad. Sci.* 1134:233–266. doi:10.1196/annals.1439.015. *Yes.*
- **Jenkins2010Avian**: Jenkins, Smallie & Diamond (2010). *Bird Conserv. Int.* 20(3):263–278. doi:10.1017/S0959270910000122. *Yes.*
- **Rioux2013Avian**: Rioux, Savard & Gerick (2013). *Avian Conserv. Ecol.* 8(2):7. doi:10.5751/ACE-00614-080207. *Yes.*
- **Loss2014Refining**: Loss, Will & Marra (2014). *PLoS ONE* 9(7):e101565. doi:10.1371/journal.pone.0101565. *Yes.*
- **Bernardino2018Bird**: Bernardino et al. (2018). *Biol. Conserv.* 222:1–13. doi:10.1016/j.biocon.2018.02.029. *Yes.* Lists spatial risk prediction as a research priority. Cite in I.
- **Biasotto2018Power**: Biasotto & Kindel (2018). *Environ. Impact Assess. Rev.* 71:110–119. doi:10.1016/j.eiar.2018.04.010. *Yes.*
- **ReboloIfran2023Power**: Rebolo-Ifrán et al. (2023). *Perspect. Ecol. Conserv.* 21(1):71–84. doi:10.1016/j.pecon.2022.10.005. *Yes.* Optional.

**Spatial risk mapping and modelling**
- **Shaw2010Modelling**: Shaw, Jenkins, Smallie & Ryan (2010). *Ibis* 152(3):590–599. doi:10.1111/j.1474-919X.2010.01039.x. *Yes.* Collision-risk model built from carcass surveys.
- **Guil2011Minimising**: Guil et al. (2011). *PLoS ONE* 6(11):e28212. doi:10.1371/journal.pone.0028212. *Yes.* Spatial aggregation of electrocution.
- **Dwyer2014Predictive**: Dwyer, Harness & Donohue (2014). *Conserv. Biol.* 28(1):159–168. doi:10.1111/cobi.12145. *Yes* (online 2013). Predictive electrocution-risk model.
- **Guil2015SpaceTime**: Guil, Colomer, Moreno-Opo & Margalida (2015). *Glob. Ecol. Conserv.* 3:379–388. doi:10.1016/j.gecco.2015.01.005. *Yes.* **Uses ringed-bird recoveries as an alternative information source; directly relevant to our ring-recovery data.** Cite in I and M.
- **PerezGarcia2017Using**: Pérez-García, DeVault, Botella & Sánchez-Zapata (2017). *Biol. Conserv.* 210:334–342. doi:10.1016/j.biocon.2017.04.033. *Yes.* Risk-prediction maps.
- **HernandezLambrano2018Where**: Hernández-Lambraño, Sánchez-Agudo & Carbonell (2018). *J. Appl. Ecol.* 55(6):2685–2697. doi:10.1111/1365-2664.13200. *Yes.* Pole-level risk model.
- **DAmico2018Bird**: D'Amico et al. (2018). *Ambio* 47(6):650–656. doi:10.1007/s13280-018-1025-z. *Yes.*
- **DAmico2019Bird**: D'Amico, Martins, Álvarez-Martínez, Porto, Barrientos & Moreira (2019). *Divers. Distrib.* 25(6):975–982. doi:10.1111/ddi.12903. *Yes.* Prioritization of species and areas.
- **Demeter2018Documenting**: Demeter et al. (2018). *Wilson J. Ornithol.* 130(3):600–614. doi:10.1676/17-031.1. *Yes.* Citizen-scientist carcass reporting at pylons. Cite in I (CS data).
- **Dixon2019Mitigation**: Dixon et al. (2019). *Wildl. Soc. Bull.* 43(3):476–483. doi:10.1002/wsb.990. *Yes.* About mitigation, not spatial modelling. Probably the "Dixon et al. 2019" that was meant; confirm.
- **Guil2022Bird**: Guil & Pérez-García (2022). *J. Environ. Manage.* 301:113890. doi:10.1016/j.jenvman.2021.113890. *Yes.* Global gaps and drivers. Cite in I.
- **Paquet2022Sensitivity**: Paquet, Swinnen, Derouaux, Devos & Verbelen (2022). *Nature Conservation* 47:215–233. doi:10.3897/natureconservation.47.73710. *Yes.* Sensitivity map; validated with 719 opportunistic carcass reports from a recording platform. **Closest application precedent for using opportunistic carcass reports.**

Combining systematic carcass surveys with opportunistic reports in a single statistical model: apart from our own preprint (**SicachaParada2023arXiv**, arXiv:2303.02088), none was found. Guil et al. (2015) and Paquet et al. (2022) use opportunistic sources separately.

**Carcass detection and persistence bias**
- **Ponce2010Carcass**: Ponce et al. (2010). *Anim. Conserv.* 13(6):603–612. doi:10.1111/j.1469-1795.2010.00387.x. *Yes.*
- **Huso2011Estimator**: Huso (2011). *Environmetrics* 22(3):318–329. doi:10.1002/env.1052. *Yes* (online 2010).
- **KornerNievergelt2011New**: Korner-Nievergelt et al. (2011). *Wildlife Biol.* 17(4):350–363. doi:10.2981/10-121. *Yes.*
- **Bernardino2013Estimating**: Bernardino, Bispo, Costa & Mascarenhas (2013). *N. Z. J. Zool.* 40(1):63–74. doi:10.1080/03014223.2012.758155. *Yes.*
- **Borner2017Bird**: Borner, Duriez, Besnard, Robert, Carrere & Jiguet (2017). *Ecosphere* 8(11):e01966. doi:10.1002/ecs2.1966. *Yes.* Persistence and detection specific to powerlines.
- **DominguezdelValle2020Factors**: Domínguez del Valle, Cervantes Peralta & Jaquero Arjona (2020). *J. Appl. Ecol.* 57(10):1926–1935. doi:10.1111/1365-2664.13714. *Yes.* Searches with dogs versus humans; relevant because the OPTIPOL surveys used a dog. Use it in D to qualify the "perfect detection" assumption.
- **Bevanger2014OPTIPOL**: Bevanger et al. (2014). *OPTIPOL final report, findings 2009–2014.* NINA Report **1012**, 92 pp. *Partly verified.* The report exists, but the PDF could not be downloaded. Its citation line prints "1014", while its headers and URL say 1012. The full author list was not verified.

---

## 3. Verification table for the draft's references

| Draft citation | Status | Verified details / correction |
|---|---|---|
| Fithian et al. 2015 | Verified | MEE 6(4):424–438, doi:10.1111/2041-210X.12242 (online 2014) |
| Koshkina et al. 2017 | Verified | MEE 8(4):420–430, doi:10.1111/2041-210X.12738 |
| Pacifici et al. 2017 | Verified | Ecology 98(3):840–850, doi:10.1002/ecy.1710 |
| Miller et al. 2019 | Verified | MEE 10(1):22–37, doi:10.1111/2041-210X.13110 |
| Isaac et al. 2020 | Verified | TREE 35(1):56–67, doi:10.1016/j.tree.2019.08.006 |
| Simmonds et al. 2020 | Verified | Ecography 43(10):1413–1422, doi:10.1111/ecog.05146 |
| Zipkin et al. 2021 | Verified | Front. Ecol. Environ. 19(1):30–38, doi:10.1002/fee.2290 |
| Zipkin et al. 2023 | Verified (most likely match) | Integrated community models, J. Anim. Ecol. 92(12):2248–2262, doi:10.1111/1365-2656.14012 |
| Adjei et al. 2023 | Verified, ambiguous | Two 2023 preprints exist and neither has a journal version: (a) arXiv:2311.06755 (point process framework); (b) Authorea doi:10.22541/au.169843047.75301732/v1 (structural model of data collection). Cite the one that defines the τ·ψ·δ decomposition. |
| Mostert & O'Hara 2023 | Verified | MEE 14(5):1200–1207, doi:10.1111/2041-210X.14091 |
| Twining et al. 2024 | Verified | J. Appl. Ecol. 61(6):1441–1459, doi:10.1111/1365-2664.14633 |
| Mäkinen et al. 2024 | Verified | GEB 33(3):356–370, doi:10.1111/geb.13792 |
| Mostert et al. 2025 | Verified (most likely match) | intSDM, Ecol. Evol. 15(3):e71029, doi:10.1002/ece3.71029 |
| Goldstein et al. 2026 | Verified | J. Anim. Ecol. 95(4):591–604, doi:10.1111/1365-2656.70210 |
| Mäkinen et al. 2026 | Verified | Mäkinen, Cohen & Jetz, Divers. Distrib. 32(3):e70157, doi:10.1111/ddi.70157 |
| Hostetler et al. 2025 | Probable match; confirm | MEE 16(2):362–376, doi:10.1111/2041-210X.14467 (data integration for migratory connectivity). No other ISDM paper with Hostetler as first author in 2025 was found. |
| Clare et al. 2025 | Verified | Divers. Distrib. 31(5):e70034, doi:10.1111/ddi.70034 (a PS paper; move it to the PS section) |
| Bowler et al. 2025 | Probable match; confirm | Biol. Rev. 100(1):50–67, doi:10.1111/brv.13127. Alternative: Bowler et al. 2025, *Ecol. Solut. Evid.*, "Predicting detection probabilities…" |
| de Oliveira Junior & Velazco 2025 | Verified | MEE 16(7):1404–1412, doi:10.1111/2041-210X.70074 (`adm` R package) |
| Kéry et al. 2022 | **Not found as cited** | Crossref and OpenAlex have no 2022 paper with Kéry as first author. Candidates: Strebel, Kéry et al. 2022 (J. Biogeogr. 49(3):563–575); Doser, Finley, Kéry & Zipkin 2022 (MEE 13(8)); Schaub & Kéry 2022 (book, *Integrated Population Models*, Academic Press); Kéry et al. 2024 (Ecology 105(5):e4292). Ask the co-author who added it. |
| Fandos et al. 2021 | Verified | Ecosphere 12(4):e03469, doi:10.1002/ecs2.3469. Note: about PS in occupancy, so also cite in the PS section |
| Waldock et al. 2022 | Verified | Ecography 2022(1):e05694, doi:10.1111/ecog.05694 |
| Johnston et al. 2015 | Verified | Ecol. Appl. 25(7):1749–1756, doi:10.1890/14-1826.1 |
| Green & Plotkin 2007 | Verified | Ecol. Lett. 10(11):1037–1045, doi:10.1111/j.1461-0248.2007.01101.x |
| Williams & Araújo 2000 | Verified | Proc. R. Soc. B 267(1456):1959–1966, doi:10.1098/rspb.2000.1236 |
| Gelfand & Shirota 2019 | Verified | Ecol. Monogr. 89(3):e01372, doi:10.1002/ecm.1372 |
| Johnston et al. 2023 | Verified | Johnston, Matechou & Dennis, MEE 14(1):103–116, doi:10.1111/2041-210X.13834 |
| *Other draft citations checked* | | |
| Diggle et al. 2010; Rue et al. 2009; Lindgren et al. 2011; Simpson et al. 2016; Bachl et al. 2019 | Verified | See §2 |
| Wang et al. 2021 | Corrected | **Wang & Furrer (2021)**, CSDA 161:107240 (two authors) |
| Roksvåg et al. 2020 | Verified | HESS 24(8):4109–4133 |
| Greenland 1992 | Verified | Stat. Med. 11(9):1209–1223 |
| Banerjee et al. 2015 | Corrected | The 2nd edition is dated 2014 by the publisher (CRC, doi:10.1201/b17115). A 3rd edition (Banerjee, Gelfand & Carlin 2025) adds a fusion and PS chapter |
| Bevanger et al. 2014 | Corrected | NINA Report 1012 (not 1014) |
| Sicacha-Parada et al. 2021 / 2022 | Verified | Spatial Statistics 42:100446; JABES 27(3):562–591 |
| Drewitt & Langston 2008; Monsarrat et al. 2019 | Verified | See §2 |
| Burden et al. 2015 (numerical analysis textbook) | Not verified | Outside scope. Replace it with Lindgren et al. 2024 (arXiv:2407.00791) for the fixed-point linearization. |

---

## 4. Journal recommendation

| Journal | Fit with the thesis | Format (source) | Recent related papers |
|---|---|---|---|
| **JRSS C** | Very good. Its scope statement says Series C papers may contribute by "demonstrating the innovative combination of existing advanced statistical methods, for a real applied context", with the application central and named in the title. This directly neutralizes the "assembly of known ideas" critique. Papers that only apply well-established methods are excluded, so the identifiability argument must be explicit. | Above 24 journal pages (12,000 words) is "unlikely to be accepted"; extra material can go in a supplement (RSS Notes for Authors, Feb 2025; verified) | Diggle 2010; Chakraborty 2011; Dinsdale 2019 |
| **AoAS** | Very good, but the bar is high. Applied problems that motivate methodology; PS and point-process ecology papers appear regularly. | IMS guidance says most papers do not exceed about 20 pages (secondary source; check current IMS page) | Watson 2019; Watson 2021; Yuan 2017; Zidek 2014; Warton & Shepherd 2010 |
| **MEE** | Good only if reframed as a general method ("correcting preferentially sampled surveys with opportunistic data"), with reusable inlabru code and a short case study. Desk-rejection rate is just under 50%; narrow, system-specific or minor-advance papers are rejected (MEE blog, May 2026). | Research Article about 7,000–7,500 words; Applications about 3,500 (blog and editorial examples; check the guidelines) | Conn 2017; Botella 2021; Dovers 2024; Mostert & O'Hara 2023 |
| **JABES** | Very good scope fit (applied statistics in ecology and environment; data and code required). Moderate impact. | No page limit found; abstract about 200 words (journal page via search) | Amaral 2024; Sicacha-Parada 2022; Hsiao & Waller 2026 |
| **Environmetrics** | Good: PS and carcass-estimation precedents. | Limit not verified | Gelfand 2012; Huso 2011; Qiang & Craigmile 2026; Whetten 2026 |
| **Spatial Statistics** (regular issue) | Same journal whose reviewer judged the manuscript a domain-specific case study rather than a methodological contribution. Viable only with the reframed thesis, and risky. | Not checked | Sicacha-Parada 2021; Silva 2025; Shirota & Gelfand 2022 |
| **Biometrics** | Weaker. Expects a stronger methodological or theoretical advance; length is tight. | About 25 pages including references (journal LaTeX template, secondary source) | Giraud 2016 |
| **Ecography** | Moderate. Methods papers appear (Simmonds 2020; Martino 2021), but the scope is macroecology and biogeography. | Not verified (guidelines page unavailable) | — |
| **Ecological Applications** | Moderate. Values the powerline management application; the statistical novelty would count for less. | Reportedly 60 double-spaced pages (secondary source) | Rufener 2021; Johnston 2015 |

**Ranked recommendation for a high-impact venue, given the thesis in §1:**
1. **JRSS C**. Its stated scope is a near-exact match for "innovative combination of existing advanced methods motivated by a real application". The applied problem (powerline mortality) can stay in the title. The 12,000-word ceiling accommodates the simulation and case study. *Condition:* the PS identifiability via CS data must be the headline result, backed by the new factorial simulation and the prior sensitivity analysis.
2. **AoAS**. Similar fit and higher prestige, with the most directly comparable PS and point-process papers (Watson et al.). The novelty bar is higher, so a semi-formal identifiability result (the errors-in-variables / information argument) would strengthen it considerably.
3. **MEE**. Highest visibility for ecologists, but only after reframing to a general, reusable method in about 7,000 words, with code. A presubmission inquiry is advisable; the 16-day timeline makes a deep reframe risky.

*Fallback if time or results are weaker:* JABES (best scope fit, lowest risk) or Environmetrics.
