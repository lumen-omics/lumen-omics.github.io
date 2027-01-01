// Example datasets with their opening views.

const cell = [{ type: 'tissue', w: 6, h: 8 }, { type: 'embedding', w: 3, h: 8 }, { type: 'groups', w: 3, h: 4 }, { type: 'genes', w: 3, h: 4 }];
export const EXAMPLES = [
  { id: 'lymph', title: 'Human lymph node', tech: 'Visium', size: '4,035 spots, 3,587 genes', text: 'Find germinal centers from raw counts, over the H&E image.', gene: 'CXCL13', genes: ['CXCL13', 'CR2', 'MS4A1', 'CCL19', 'CCL21', 'CD3D', 'IGKC', 'IGHG1'],
    views: [{ type: 'tissue', w: 5, h: 8 }, { type: 'tissue', w: 4, h: 8, color: { kind: 'gene', name: 'CCL21' } }, { type: 'genes', w: 3, h: 4 }, { type: 'groups', w: 3, h: 4 }, { type: 'embedding', w: 5, h: 6 }, { type: 'dots', w: 7, h: 6 }, { type: 'about', w: 4, h: 5 }, { type: 'table', w: 8, h: 5 }] },
  { id: 'xenium', title: 'Human breast cancer', tech: 'Xenium', size: '167,780 cells, 313 genes', text: 'A whole tumor section at single-cell resolution.', genes: ['ERBB2', 'LUM', 'ACTA2', 'CD3E', 'CD68', 'PECAM1', 'KRT15', 'FASN'],
    views: [...cell, { type: 'dots', w: 6, h: 6 }, { type: 'violins', w: 6, h: 6 }, { type: 'histogram', w: 4, h: 5 }, { type: 'table', w: 8, h: 5 }] },
  { id: 'merfish', title: 'Mouse hypothalamus in 3D', tech: 'MERFISH', size: '73,655 cells, 161 genes, 12 sections', text: 'Registered sections, stacked. Turn the tissue and wrap a cell class in a surface.', genes: ['Nnat', 'Mbp', 'Gad1', 'Slc17a6', 'Cd24a', 'Aqp4'],
    views: [{ type: 'tissue3d', w: 6, h: 8 }, { type: 'tissue3d', w: 3, h: 8, color: { kind: 'gene', name: 'Cd24a' } }, { type: 'groups', w: 3, h: 4 }, { type: 'genes', w: 3, h: 4 }, { type: 'composition', w: 6, h: 6 }, { type: 'dots', w: 6, h: 6 }, { type: 'embedding', w: 4, h: 5 }, { type: 'about', w: 4, h: 5 }, { type: 'table', w: 4, h: 5 }] },
  { id: 'seqfish', title: 'Mouse embryo', tech: 'seqFISH', size: '19,416 cells, 351 genes', text: 'Organs taking shape, with 22 annotated cell types.', genes: ['Meox1', 'Shh', 'Hoxb9', 'Foxf1', 'Sox2', 'Popdc2'],
    views: [...cell, { type: 'matrix', w: 5, h: 7 }, { type: 'dots', w: 7, h: 7 }, { type: 'curves', w: 6, h: 5 }, { type: 'table', w: 6, h: 5 }] },
  { id: 'slideseq', title: 'Mouse hippocampus', tech: 'Slide-seqV2', size: '41,786 beads, 2,000 genes', text: 'The CA fields and dentate gyrus at near-cellular resolution.', genes: ['Ttr', 'Cabp7', 'C1ql2', 'Mbp', 'Plp1'],
    views: [...cell, { type: 'dots', w: 6, h: 6 }, { type: 'violins', w: 6, h: 6 }, { type: 'table', w: 8, h: 5 }, { type: 'about', w: 4, h: 5 }] },
  { id: 'imc', title: 'Breast cancer proteins', tech: 'Imaging mass cytometry', size: '4,668 cells, 34 markers', text: 'Protein markers instead of genes, with the same statistics.',
    views: [{ type: 'tissue', w: 5, h: 8, tiles: true }, { type: 'embedding', w: 4, h: 8 }, { type: 'groups', w: 3, h: 4 }, { type: 'genes', w: 3, h: 4 }, { type: 'matrix', w: 5, h: 7 }, { type: 'curves', w: 7, h: 7 }, { type: 'dots', w: 7, h: 6 }, { type: 'about', w: 5, h: 6 }] },
  { id: 'intestine', title: 'Mouse small intestine', tech: 'Visium HD', size: '346,075 bins, 18,616 genes', text: 'A whole transcriptome in 8 µm bins. Any gene loads when you ask for it.', genes: ['Defa21', 'Fabp2', 'Apoa1', 'Igkc', 'Lyz1', 'Muc2', 'Lgr5', 'Acta2'],
    views: [{ type: 'tissue', w: 6, h: 9 }, { type: 'tissue', w: 3, h: 9, color: { kind: 'gene', name: 'Defa21' } }, { type: 'groups', w: 3, h: 4 }, { type: 'genes', w: 3, h: 5 }, { type: 'embedding', w: 5, h: 7 }, { type: 'dots', w: 7, h: 7 }, { type: 'about', w: 4, h: 5 }, { type: 'table', w: 8, h: 5 }] },
  { id: 'ageing', title: 'Aging mouse brain', tech: 'MERFISH', size: '378,918 cells, 374 genes, 12 mice', text: 'Mice at 4, 24 and 90 weeks. Test what changes with age, and whether white matter changes more.', gene: 'C4b', genes: ['C4b', 'Serpina3n', 'Il33', 'Apoe', 'Gfap', 'B2m'], compare: ['4 weeks', '90 weeks'], parts: ['White or gray matter'], within: ['Cell type', 'Oligodendrocytes'],
    views: [{ type: 'tissue', w: 6, h: 9 }, { type: 'groups', w: 3, h: 9 }, { type: 'genes', w: 3, h: 9 }, { type: 'samples', w: 7, h: 7 }, { type: 'volcano', w: 5, h: 7 }, { type: 'table', w: 8, h: 6 }, { type: 'about', w: 4, h: 6 }] },
  { id: 'alzheimer', title: 'Alzheimer’s model, six brains', tech: 'Xenium', size: '346,092 cells, 6 samples', text: 'Two genotypes at three ages. Align samples, name cells and test what changes.', genes: ['Gfap', 'Trem2', 'Cst3', 'Slc17a7', 'Gad1', 'Mbp', 'Apoe'],
    views: [{ type: 'tissue', w: 6, h: 8 }, { type: 'groups', w: 3, h: 8 }, { type: 'genes', w: 3, h: 8 }, { type: 'samples', w: 7, h: 7 }, { type: 'volcano', w: 5, h: 7 }, { type: 'dots', w: 7, h: 6 }, { type: 'table', w: 5, h: 6 }, { type: 'about', w: 4, h: 5 }] },
  { id: 'cosmx', title: 'Human lung cancer', tech: 'CosMx', size: '87,618 cells, 960 genes', text: 'Tumor nests, immune cells and stroma, with two protein stains.', genes: ['KRT19', 'COL1A1', 'IGHG1', 'CD74', 'CXCL8', 'PECAM1'],
    views: [...cell, { type: 'dots', w: 6, h: 6 }, { type: 'matrix', w: 6, h: 6 }, { type: 'table', w: 8, h: 5 }, { type: 'about', w: 4, h: 5 }] },
  { id: 'merscope', title: 'Human ovarian cancer', tech: 'MERSCOPE', size: '67,773 cells, 500 genes', text: 'An immuno-oncology panel in one section of a tumor.', genes: ['EPCAM', 'COL1A1', 'CD3E', 'CD68', 'PECAM1', 'MKI67'],
    views: [...cell, { type: 'dots', w: 6, h: 6 }, { type: 'curves', w: 6, h: 6 }, { type: 'table', w: 8, h: 5 }, { type: 'about', w: 4, h: 5 }] },
  { id: 'starmap', title: 'Mouse hippocampus and cortex', tech: 'STARmap PLUS', size: '8,186 cells, 2,766 genes', text: 'Annotated cells in a mouse model of Alzheimer’s disease.', genes: ['Gfap', 'Slc17a7', 'Mbp', 'Cst3', 'Gad1', 'C1qa'],
    views: [...cell, { type: 'composition', w: 6, h: 6 }, { type: 'dots', w: 6, h: 6 }, { type: 'table', w: 8, h: 5 }, { type: 'about', w: 4, h: 5 }] },
  { id: 'sim3d', title: 'Simulated tissue in 3D', tech: 'Simulation', size: '40,000 cells, 60 genes', text: 'Made in your browser with a known truth, to test a method or learn the tools.', simulate: { n: 40000, three: true, seed: 1 },
    views: [{ type: 'tissue3d', w: 6, h: 8 }, { type: 'embedding', w: 3, h: 8 }, { type: 'groups', w: 3, h: 4 }, { type: 'genes', w: 3, h: 4 }, { type: 'matrix', w: 5, h: 6 }, { type: 'composition', w: 7, h: 6 }] },
];

/** Average profiles of known cell types that come with the app. */
export const REFERENCES = {
  'Mouse brain, 34 classes': { file: 'ref-mouse-brain.json', level: 'class' },
  'Mouse brain, subclasses': { file: 'ref-mouse-brain.json', level: 'subclass' },
};

/** True in a build that holds the reduced copy of Novae in models/. */
export const NOVAE_COPY = false;
export const VERSION = '2.0.0a3';
