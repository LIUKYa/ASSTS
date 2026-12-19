/* 0 Sample setup */

DATASET NAME ASSTS_RvSource.
FILTER OFF.
USE ALL.
SPLIT FILE OFF.
WEIGHT OFF.

DATASET COPY ASSTS_RvEFA.
DATASET ACTIVATE ASSTS_RvEFA.
SELECT IF (Random_grouping=1).
EXECUTE.

DATASET ACTIVATE ASSTS_RvSource.
DATASET COPY ASSTS_RvCFA.
DATASET ACTIVATE ASSTS_RvCFA.
SELECT IF (Random_grouping=2).
EXECUTE.
DATASET ACTIVATE ASSTS_RvSource.

/* 1 Sample characteristics */

DATASET ACTIVATE ASSTS_RvSource.
FREQUENCIES VARIABLES=Random_grouping.
FREQUENCIES VARIABLES=Q1 Q2 Q3 Q4 Q5.
DESCRIPTIVES VARIABLES=Q2 /STATISTICS=MEAN STDDEV MIN MAX.

/* 2 Item descriptives */

DATASET ACTIVATE ASSTS_RvSource.
DESCRIPTIVES VARIABLES=item1 TO item36
  /STATISTICS=MEAN STDDEV MIN MAX SKEWNESS KURTOSIS.

DATASET ACTIVATE ASSTS_RvEFA.
DESCRIPTIVES VARIABLES=item1 TO item36
  /STATISTICS=MEAN STDDEV MIN MAX SKEWNESS KURTOSIS.

/* 3 Item-rest correlations, inter-item correlations and alpha if item deleted */

DATASET ACTIVATE ASSTS_RvEFA.

RELIABILITY VARIABLES=item3 item8 item14 item16 item20 item21
  /SCALE('PST')=ALL
  /MODEL=ALPHA
  /STATISTICS=DESCRIPTIVE SCALE CORRELATIONS
  /SUMMARY=CORRELATIONS TOTAL.

RELIABILITY VARIABLES=item4 item6 item11 item18 item25 item36
  /SCALE('AST')=ALL
  /MODEL=ALPHA
  /STATISTICS=DESCRIPTIVE SCALE CORRELATIONS
  /SUMMARY=CORRELATIONS TOTAL.

RELIABILITY VARIABLES=item2 item12 item13 item26 item32 item33
  /SCALE('NVT')=ALL
  /MODEL=ALPHA
  /STATISTICS=DESCRIPTIVE SCALE CORRELATIONS
  /SUMMARY=CORRELATIONS TOTAL.

RELIABILITY VARIABLES=item1 item7 item9 item15 item22 item30
  /SCALE('TMT')=ALL
  /MODEL=ALPHA
  /STATISTICS=DESCRIPTIVE SCALE CORRELATIONS
  /SUMMARY=CORRELATIONS TOTAL.

RELIABILITY VARIABLES=item19 item23 item24 item31 item34 item35
  /SCALE('ACT')=ALL
  /MODEL=ALPHA
  /STATISTICS=DESCRIPTIVE SCALE CORRELATIONS
  /SUMMARY=CORRELATIONS TOTAL.

RELIABILITY VARIABLES=item5 item10 item17 item27 item28 item29
  /SCALE('FRT')=ALL
  /MODEL=ALPHA
  /STATISTICS=DESCRIPTIVE SCALE CORRELATIONS
  /SUMMARY=CORRELATIONS TOTAL.

/* 4 Extreme-group comparisons: Welch's t and Cohen's d */

DATASET ACTIVATE ASSTS_RvEFA.
DATASET COPY ASSTS_RvExtreme.
DATASET ACTIVATE ASSTS_RvExtreme.
NUMERIC other1 TO other36 (F3.0).

DO REPEAT focal=item3 item8 item14 item16 item20 item21
  /other_five=other3 other8 other14 other16 other20 other21.
  COMPUTE other_five=SUM.6(item3,item8,item14,item16,item20,item21)-focal.
END REPEAT.

DO REPEAT focal=item4 item6 item11 item18 item25 item36
  /other_five=other4 other6 other11 other18 other25 other36.
  COMPUTE other_five=SUM.6(item4,item6,item11,item18,item25,item36)-focal.
END REPEAT.

DO REPEAT focal=item2 item12 item13 item26 item32 item33
  /other_five=other2 other12 other13 other26 other32 other33.
  COMPUTE other_five=SUM.6(item2,item12,item13,item26,item32,item33)-focal.
END REPEAT.

DO REPEAT focal=item1 item7 item9 item15 item22 item30
  /other_five=other1 other7 other9 other15 other22 other30.
  COMPUTE other_five=SUM.6(item1,item7,item9,item15,item22,item30)-focal.
END REPEAT.

DO REPEAT focal=item19 item23 item24 item31 item34 item35
  /other_five=other19 other23 other24 other31 other34 other35.
  COMPUTE other_five=SUM.6(item19,item23,item24,item31,item34,item35)-focal.
END REPEAT.

DO REPEAT focal=item5 item10 item17 item27 item28 item29
  /other_five=other5 other10 other17 other27 other28 other29.
  COMPUTE other_five=SUM.6(item5,item10,item17,item27,item28,item29)-focal.
END REPEAT.

VARSTOCASES
  /MAKE item_score FROM item1 TO item36
  /MAKE rest_score FROM other1 TO other36
  /INDEX=item_no
  /KEEP=index
  /NULL=DROP.

RANK VARIABLES=rest_score (A) BY item_no
  /RANK INTO rank_low /N INTO n_per_item /TIES=LOW /PRINT=NO.
RANK VARIABLES=rest_score (D) BY item_no
  /RANK INTO rank_high /TIES=LOW /PRINT=NO.

COMPUTE limit_low=n_per_item-TRUNC(.73*n_per_item).
COMPUTE limit_high=TRUNC(.27*n_per_item)+1.
COMPUTE extreme_group=$SYSMIS.
IF (rank_low<=limit_low) extreme_group=2.
IF (rank_high<=limit_high) extreme_group=1.
VALUE LABELS extreme_group 1 'High group' 2 'Low group'.
VARIABLE LABELS item_score 'Item score'.

TEMPORARY.
SELECT IF (item_no=1).
T-TEST GROUPS=extreme_group(1 2)
  /VARIABLES=item_score
  /ES DISPLAY(TRUE)
  /CRITERIA=CI(.95).

IF (extreme_group=1) high_score=item_score.
IF (extreme_group=2) low_score=item_score.
AGGREGATE
  /OUTFILE=*
  /BREAK=item_no
  /n_high=N(high_score) /n_low=N(low_score)
  /m_high=MEAN(high_score) /m_low=MEAN(low_score)
  /sd_high=SD(high_score) /sd_low=SD(low_score).

COMPUTE v_high=sd_high**2/n_high.
COMPUTE v_low=sd_low**2/n_low.
COMPUTE t_w=(m_high-m_low)/SQRT(v_high+v_low).
COMPUTE df_w=(v_high+v_low)**2/(v_high**2/(n_high-1)+v_low**2/(n_low-1)).
COMPUTE sd_pooled=SQRT(((n_high-1)*sd_high**2+(n_low-1)*sd_low**2)/(n_high+n_low-2)).
COMPUTE cohen_d=(m_high-m_low)/sd_pooled.
COMPUTE p_raw=CDF.BETA(df_w/(df_w+t_w**2),df_w/2,.5).
EXECUTE.

/* 5 Holm adjustment */

DATASET ACTIVATE ASSTS_RvExtreme.
SORT CASES BY p_raw(A) item_no(A).
COMPUTE p_step=MIN(1,(36-$CASENUM+1)*p_raw).
DO IF ($CASENUM=1).
  COMPUTE running_max=p_step.
ELSE.
  COMPUTE running_max=MAX(running_max,p_step).
END IF.
LEAVE running_max.
COMPUTE p_holm=running_max.
EXECUTE.

SORT CASES BY item_no(A).
FORMATS item_no n_high n_low (F5.0)
  m_high m_low t_w df_w cohen_d (F9.3) p_raw p_holm (E14.4).
LIST VARIABLES=item_no n_high n_low m_high m_low t_w df_w cohen_d p_raw p_holm.
DATASET ACTIVATE ASSTS_RvEFA.
DATASET CLOSE ASSTS_RvExtreme.

/* 6 EFA: 36 candidate items */

DATASET ACTIVATE ASSTS_RvEFA.
FACTOR
  /VARIABLES item1 TO item36
  /MISSING LISTWISE
  /ANALYSIS item1 TO item36
  /PRINT UNIVARIATE INITIAL KMO EXTRACTION ROTATION
  /CRITERIA FACTORS(6) ITERATE(100)
  /EXTRACTION PAF
  /CRITERIA ITERATE(100)
  /ROTATION PROMAX(4)
  /METHOD=CORRELATION.

/* 7 EFA: 30 retained items */

DATASET ACTIVATE ASSTS_RvEFA.
FACTOR
  /VARIABLES final_item1 TO final_item30
  /MISSING LISTWISE
  /ANALYSIS final_item1 TO final_item30
  /PRINT UNIVARIATE INITIAL KMO EXTRACTION ROTATION
  /CRITERIA FACTORS(6) ITERATE(100)
  /EXTRACTION PAF
  /CRITERIA ITERATE(100)
  /ROTATION PROMAX(4)
  /METHOD=CORRELATION.

/* 8 Cronbach's alpha: EFA subsample */

DATASET ACTIVATE ASSTS_RvEFA.
FREQUENCIES VARIABLES=Random_grouping.

RELIABILITY VARIABLES=final_item7 final_item11 final_item13 final_item17 final_item18
  /SCALE('PST')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item3 final_item5 final_item9 final_item15 final_item21 final_item30
  /SCALE('AST')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item2 final_item10 final_item22 final_item27 final_item28
  /SCALE('NVT')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item1 final_item6 final_item12 final_item25
  /SCALE('TMT')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item16 final_item19 final_item20 final_item26 final_item29
  /SCALE('ACT')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item4 final_item8 final_item14 final_item23 final_item24
  /SCALE('FRT')=ALL
  /MODEL=ALPHA.

/* 9 Cronbach's alpha: CFA subsample */

DATASET ACTIVATE ASSTS_RvCFA.
FREQUENCIES VARIABLES=Random_grouping.

RELIABILITY VARIABLES=final_item7 final_item11 final_item13 final_item17 final_item18
  /SCALE('PST')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item3 final_item5 final_item9 final_item15 final_item21 final_item30
  /SCALE('AST')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item2 final_item10 final_item22 final_item27 final_item28
  /SCALE('NVT')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item1 final_item6 final_item12 final_item25
  /SCALE('TMT')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item16 final_item19 final_item20 final_item26 final_item29
  /SCALE('ACT')=ALL
  /MODEL=ALPHA.

RELIABILITY VARIABLES=final_item4 final_item8 final_item14 final_item23 final_item24
  /SCALE('FRT')=ALL
  /MODEL=ALPHA.

DATASET ACTIVATE ASSTS_RvSource.
DATASET CLOSE ASSTS_RvCFA.
DATASET CLOSE ASSTS_RvEFA.
