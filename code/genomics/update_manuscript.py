"""Insert the completed descriptive candidate analysis into the existing strain section."""
from pathlib import Path
import shutil
r=Path(__file__).resolve().parents[2];paper=r/'paper'
results=r'''Known susceptibility alleles occurred across strains with different organ-specific lesion spectra. Public strain genomes identified the \textit{Abcc6} rs32756904 risk allele in 129S1/SvImJ, C3H/HeJ, DBA/2J and KK/HlJ mice, consistent with earlier characterisation of this allele \citep{berndt2013abcc6}. Across the 12- and 20-month cohorts, cardiac mineralisation was diagnosed in 26 of 36 DBA/2J mice and 29 of 41 KK/HlJ mice, compared with none of 58 129S1/SvImJ mice or 39 C3H/HeJ mice. Extracardiac mineralisation occurred in all four carrier strains, with different frequencies and age--sex distributions (Suppl. Fig.~\ref{fig:abcc6}). Cardiac mineralisation also occurred in strains carrying the reference allele, including A/J, BALB/cByJ and C57BL/10J. These observations describe variation in lesion expression among genetic backgrounds sharing a characterised susceptibility allele.

A second candidate linked strain-specific pathology to the diagnostic scope of lymphoma. The published 1,641-bp deletion overlapping \textit{Hmga1b} was present in the deposited SJL calls and in three wild-derived strains; its reported specificity concerns the classical-strain comparison \citep{ren2026sv}. Among SJL/J females, direct lymphoma diagnoses occurred in none of ten mice examined at six months and 12 of 20 examined at 12 months. Extending the endpoint to descendants of lymphoma in MPATH included plasma-cell neoplasms and increased the latter count to 15 of 20 (Suppl. Fig.~\ref{fig:sjl}). This difference identifies the pathological scope represented by the broader ontology category.

'''
p=paper/'sections/results.tex';s=p.read_text();anchor='\\subsection{Lesions co-occur within reproductive glands, pancreas and vertebral structures}'
assert anchor in s and 'Known susceptibility alleles occurred' not in s
p.write_text(s.replace(anchor,results+anchor))
methods=r'''\subsection{Literature-defined susceptibility alleles}
We examined two literature-defined candidates descriptively: \textit{Abcc6} rs32756904 and the published SJL \textit{Hmga1b} deletion \citep{berndt2013abcc6,ren2026sv}. For \textit{Abcc6}, we extracted the gene interval from the Mouse Genomes Project REL-2112-v8 SNP calls on GRCm39 using \texttt{bcftools}. Ensembl placed rs32756904 at chromosome~7 position~45,652,005 with forward-strand alleles G/A; the A risk allele corresponds to the reverse-strand T allele named by MGI. Exact strain names and documented MGI aliases supplied 25 matched samples. We retained homozygous genotypes with the release's high-confidence FI flag equal to one, leaving 24 strain genotypes, of which 23 had mice in the 12- or 20-month cohorts. Genotypes describe public strain genomes rather than sequencing of the necropsied animals.

Cardiac fibrosis and mineralisation endpoints combined pathological descendants with explicit anatomical organ-component groups. These groups preserve organ involvement separately from anatomical subclass assertions. Extracardiac mineralisation comprised mineralisation diagnoses at the other annotated sites. We tabulated affected and necropsied mice within strain, sex and sampling cohort, keeping terminal examinations separate. The minimum eligibility rule for a genetic association model required five independently represented carrier strains and five noncarrier strains; the four \textit{Abcc6} carrier strains supported descriptive comparisons. Wilson intervals for individual strata accompany the exported counts.

For \textit{Hmga1b}, we inspected the checksum-verified structural-variant release deposited by Ren and colleagues (Zenodo DOI 10.5281/zenodo.15284878), retaining the supplied genotype and call status for every sample. Missing genotypes remained uncalled. The four reported deletion carriers were SJL, CAST, MOLF and SPRET. We compared the direct MPATH lymphoma annotation with its archived subclass closure and exported the additional diagnostic terms. These endpoints distinguish the broad pathological category from the specific lymphoma phenotype described in the genetic literature. The candidate analyses report lesion spectra and genotype support without locus-association probabilities.

'''
p=paper/'sections/methods.tex';s=p.read_text();p.write_text(s.replace('\\subsection{Reproducibility}',methods+'\\subsection{Reproducibility}'))
discussion=r'''The candidate-allele comparisons connect these strain differences to established susceptibility mechanisms. Distinct cardiac and extracardiac lesion spectra among \textit{Abcc6} risk-allele carriers are consistent with the organ specificity and background dependence described previously in this ageing programme \citep{berndt2013abcc6}. This is a reinterpretation of related cohort material and requires independent animals for replication. The \textit{Hmga1b} candidate motivates a more specific pathological assessment of SJL lymphomas \citep{ren2026sv}: immunophenotyping and slide review would establish correspondence with the germinal-centre B-cell disease in that study. The available genotype calls and strain representation limit locus-level inference, while the separation of direct diagnoses from ontology descendants makes the phenotype definition explicit.

'''
p=paper/'sections/discussion.tex';s=p.read_text();anchor='The lesion co-occurrence results identify focused hypotheses';assert anchor in s;p.write_text(s.replace(anchor,discussion+anchor))
figures=r'''\clearpage
\begin{figure}[p]
\centering
\includegraphics[width=\textwidth,height=0.76\textheight,keepaspectratio]{genomics/Abcc6_pathology.pdf}
\caption{Pathology among strains with high-confidence \textit{Abcc6} rs32756904 genotypes. Cells show affected mice over necropsied mice within sex and fixed-age cohort. Public strain genotypes identify four A/A risk-allele carriers, shown above the horizontal line, and G/G strains below it. Colours show the fraction carrying each recorded endpoint; grey cells contain no mice. The 23 strains with high-confidence genotypes and fixed-age pathology are all displayed. Cardiac mineralisation, extracardiac mineralisation and cardiac fibrosis are separate endpoints. Counts describe diagnosed lesions; unrecorded tissue abnormalities remain unobserved.}\label{fig:abcc6}
\end{figure}
\clearpage
\begin{figure}[p]
\centering
\includegraphics[width=\textwidth]{genomics/SJL_lymphoma.pdf}
\caption{Lymphoma diagnoses in SJL/J mice by sampling group. Dark bars represent direct lymphoma annotations; pale bars add mice included through plasma-cell diagnoses in the archived MPATH descendant closure. Counts give affected mice over necropsied mice. The fixed-age and terminal groups are separate samples. No male 12-month or either-sex 20-month SJL group is available. These pathological categories do not establish the immunophenotype of individual tumours.}\label{fig:sjl}
\end{figure}
'''
p=paper/'main.tex';s=p.read_text();p.write_text(s.replace('\\end{document}',figures+'\\end{document}'))
(paper/'figures/genomics').mkdir(exist_ok=True)
for name in ['Abcc6_pathology.pdf','SJL_lymphoma.pdf']:shutil.copy2(r/'code/results/genomics/figures'/name,paper/'figures/genomics'/name)
print('Added candidate results to existing strain subsection and two supplementary figures.')
