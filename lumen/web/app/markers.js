// Marker lists for naming cell groups. Widely used markers from the literature; edit them in the app to suit your tissue.
export const MARKERS = {
  'Immune and stroma': `B cell: MS4A1, CD79A, CD79B, CD19, BANK1
Germinal center B cell: BCL6, AICDA, MKI67, RGS13, MEF2B
Plasma cell: MZB1, JCHAIN, XBP1, SDC1, IGHG1, DERL3
CD4 T cell: CD3E, CD3D, CD4, IL7R, TCF7
CD8 T cell: CD3E, CD3D, CD8A, CD8B, GZMK
Regulatory T cell: FOXP3, IL2RA, CTLA4, TNFRSF4
NK cell: NKG7, GNLY, KLRD1, NCAM1, PRF1
Macrophage: CD68, CD163, C1QA, C1QB, MRC1, MS4A7
Monocyte: CD14, FCN1, S100A8, S100A9, VCAN
Dendritic cell: CD1C, CLEC9A, FCER1A, CLEC10A, LAMP3
Follicular dendritic cell: CR2, FDCSP, CLU, CXCL13
Mast cell: TPSAB1, CPA3, KIT, MS4A2
Neutrophil: CSF3R, FCGR3B, CXCR2, S100A8
Endothelial: PECAM1, VWF, CLDN5, KDR, CDH5
Fibroblast: COL1A1, COL1A2, DCN, LUM, PDGFRA
Smooth muscle or pericyte: ACTA2, TAGLN, MYH11, RGS5, PDGFRB
Epithelial: EPCAM, KRT8, KRT18, CDH1, KRT19
Adipocyte: ADIPOQ, PLIN1, LEP, FABP4`,
  Brain: `Excitatory neuron: SLC17A7, SLC17A6, NEUROD6, SATB2, CAMK2A
Inhibitory neuron: GAD1, GAD2, SLC32A1, PVALB, SST, VIP
Oligodendrocyte: MBP, PLP1, MOG, MOBP, OPALIN
Oligodendrocyte precursor: PDGFRA, CSPG4, OLIG2, GPR17, SOX10
Astrocyte: GFAP, AQP4, GJA1, ALDH1L1, NTSR2
Microglia: CX3CR1, P2RY12, TMEM119, CSF1R, C1QA
Ependymal cell: FOXJ1, CD24A, TMEM212, CCDC153, SPAG16
Endothelial: CLDN5, PECAM1, KDR, CD93, LY6A
Pericyte or smooth muscle: ACTA2, RGS5, PDGFRB, CARMN, PLN
Fibroblast (meninges): DCN, COL1A1, IGF2, FMOD, SLC13A4
Dopaminergic neuron: TH, SLC6A3, DDC
Cholinergic neuron: CHAT, SLC18A3, SLC5A7`,
  Intestine: `Stem cell: LGR5, OLFM4, ASCL2, SMOC2
Dividing cell: MKI67, TOP2A, CCNB1, PCNA
Enterocyte: FABP1, FABP2, APOA1, ALPI, ANPEP
Colonocyte: CA1, CA2, SLC26A3, GUCA2A, AQP8
Goblet cell: MUC2, TFF3, FCGBP, CLCA1, SPINK4
Paneth cell: LYZ1, DEFA24, DEFA21, MMP7, DEFA5, DEFA6
Enteroendocrine cell: CHGA, CHGB, NEUROD1, PYY, GCG
Tuft cell: DCLK1, TRPM5, POU2F3, IL25
Plasma cell: JCHAIN, IGHA1, IGHA, MZB1, IGKC
B cell: MS4A1, CD79A, CD79B, CD19
T cell: CD3E, CD3D, CD3G, TRAC, TRBC2
Macrophage: CD68, C1QA, C1QB, CD163, LYZ2
Fibroblast: COL1A1, COL3A1, DCN, LUM
Smooth muscle: ACTA2, MYH11, DES, TAGLN
Endothelial: PECAM1, VWF, KDR, CDH5
Enteric glia: PLP1, S100B, SOX10, GFAP`,
  Breast: `Luminal epithelial: KRT8, KRT18, EPCAM, ESR1, GATA3, FOXA1
Basal or myoepithelial: KRT5, KRT14, KRT17, ACTA2, MYLK, OXTR
Tumor, HER2 high: ERBB2, FASN, GRB7, CEACAM6, KRT8
Dividing cell: MKI67, TOP2A, CENPF
Fibroblast: LUM, POSTN, PDGFRA, CXCL12, CCDC80
Endothelial: PECAM1, VWF, KDR, CAV1
Macrophage: CD68, CD163, ITGAX, LYZ, C1QA
T cell: CD3E, IL7R, CD4, CD8A, TRAC
B cell: MS4A1, CD79A, BANK1, CD19
Plasma cell: MZB1, TNFRSF17, SLAMF7, CD79A
Mast cell: CPA3, TPSAB1, KIT
Adipocyte: ADIPOQ, LEP, PLIN4`,
};
/** Read "Name: gene, gene" lines. */
export const parseLists = (text) => text.split('\n').map((l) => l.trim()).filter((l) => l && !l.startsWith('#')).map((l) => {
  const gmt = l.split('\t');
  if (gmt.length > 2) return { name: gmt[0], genes: gmt.slice(2).filter(Boolean) };
  const at = l.indexOf(':');
  if (at < 1) throw Error(`Write each line as “Name: gene, gene”. This one has no colon: ${l.slice(0, 40)}`);
  return { name: l.slice(0, at).trim(), genes: l.slice(at + 1).split(/[,;\s]+/).filter(Boolean) };
});
/** The list that fits a dataset best. */
export const guessList = (d) => { const t = `${d.title} ${d.text}`.toLowerCase(); return /brain|hippocamp|cortex|hypothal|cereb/.test(t) ? 'Brain' : /intestin|colon|gut/.test(t) ? 'Intestine' : /breast/.test(t) ? 'Breast' : 'Immune and stroma'; };
/** Read "Region: gene, gene | word, word" lines. The words are looked for in cell type names. */
export const parseRegions = (text) => text.split('\n').map((l) => l.trim()).filter((l) => l && !l.startsWith('#')).map((l) => {
  const [left, right = ''] = l.split('|'), [one] = parseLists(left);
  return { ...one, words: right.split(',').map((w) => w.trim()).filter(Boolean) };
});
/** The region list that fits a dataset best. */
export const guessRegions = (d) => { const t = `${d.title} ${d.text}`.toLowerCase(); return /lymph|tonsil|spleen/.test(t) ? 'Lymphoid tissue' : /dorsolateral|dlpfc|prefrontal/.test(t) ? 'Cerebral cortex, layers' : /tumou?r|cancer|carcinoma/.test(t) ? 'Tumor' : /brain|hippocamp|cortex|hypothal|cereb/.test(t) ? 'Brain, regions' : /intestin|colon|gut/.test(t) ? 'Intestine, wall and crypts' : 'Lymphoid tissue'; };
