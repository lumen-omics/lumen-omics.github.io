"""The worked examples of the guide: the page, its example, the steps to replay and the pictures to take."""
T = lambda type, **more: [type, more]
GROUPS = [
 ("Start", [
  dict(id="readme", title="README", text="What Lumen does, all its analyses, the examples and how it was checked.", cover="views-1.webp"),
  dict(id="first-look", title="A first look", text="Open an example and explore linked views.", example="lymph", steps=[["cells"], ["set", "Cluster"]], shots={"1": "page", "2": "tissue", "3": "embedding"}),
  dict(id="views", title="The views", text="What each view shows and how they work together.", example="lymph", steps=[["cells"], ["markers"], ["view", "violins"], ["view", "composition"], ["group", "Cluster", "Cluster 2"]], shots={"1": "window", "3": "composition", "4": "groups", "5": "genes"}, more=[[["gene", "CXCL13"]], {"2": "violins"}]),
  dict(id="privacy", title="Where your data stay", text="Everything runs on your device. What is loaded, and what is never sent.", cover="privacy.webp"),
  dict(id="own-data", title="Your own data", text="Which files Lumen reads and how to prepare them."),
 ]),
 ("Cells", [
  dict(id="quality", title="Check quality", text="Find weak cells and see where they lie.", example="lymph", steps=[["qc"], ["view", "histogram"], ["number", "Total counts"]], shots={"1": "tissue", "2": "histogram"}),
  dict(id="clusters", title="Find cell groups", text="Clusters, a map of cells, and finer parts of one group.", example="lymph", steps=[["cells", {"resolution": 1}], ["markers"], ["group", "Cluster", "Cluster 1"], ["sub", {"resolution": 0.5}], ["set", "Cluster"]], shots={"1": "embedding", "2": "dots", "3": "tissue"}),
 ]),
 ("Names", [
  dict(id="name-cells", title="Name cell types", text="From marker genes, a reference, or a CellTypist model.", example="xenium", steps=[["annotate"]], shots={"1": "tissue", "2": "matrix"}),
  dict(id="name-domains", title="Name tissue domains", text="A suggested name for each region, with its evidence.", example="starmap", steps=[["name", {"of": "BANKSY domain", "cells": "Cell type"}]], shots={"1": "tissue", "2": "table", "3": "matrix"}),
 ]),
 ("Tissue", [
  dict(id="spatial-genes", title="Find genes with a pattern", text="Spatial genes, hot spots and gradients.", example="lymph", steps=[["graph"], ["svg"], ["gene", "CXCL13"], ["hot"]], shots={"1": "table", "3": "tissue"}, more=[[["gene", "CXCL13"]], {"2": "tissue"}]),
  dict(id="neighbors", title="See who is next to whom", text="Neighborhoods, distances and niches.", example="imc", steps=[["graph"], ["near"], ["pairs"], ["niche", {}]], shots={"1": "tissue", "2": "curves", "3": "matrix"}),
  dict(id="domains", title="Divide tissue into domains", text="Spatial domains and the Novae foundation model.", example="starmap", steps=[["graph"], ["domains", {"k": 7}], ["agree", {"a": "Spatial domain", "b": "Region"}]], shots={"2": "matrix"}, more=[[["set", "Spatial domain"]], {"1": "tissue"}]),
  dict(id="activity", title="Score pathways and factors", text="Pathway and transcription factor activity in each cell.", example="lymph", steps=[["cells"], ["graph"], ["activity", {"kind": "Transcription factors (CollecTRI)"}]], shots={"2": "matrix", "3": "table"}, more=[[["number", "E2F4 activity"]], {"1": "tissue"}]),
  dict(id="signals", title="Look for cell signals", text="Ligands and receptors in neighboring cells.", example="lymph", steps=[["cells"], ["graph"], ["signal", {"list": "connectomeDB2020, 2,264 pairs", "permutations": 500}], ["gene", "CCL21"]], shots={"1": "table", "2": "tissue"}),
  dict(id="three-d", title="Explore tissue in 3D", text="Stacked sections, surfaces and depth.", example="merfish", steps=[["group", "Cell class", "Ependymal"], ["surface"], ["group", "Cell class", "Ependymal"]], shots={"1": "tissue3d"}),
 ]),
 ("Differences", [
  dict(id="two-groups", title="Compare two groups of cells", text="Genes and gene sets that differ.", example="xenium", steps=[["between", {}], ["sets"]], shots={"1": "volcano", "2": "table"}),
  dict(id="samples", title="Compare samples", text="Conditions with animals or patients as replicates.", example="ageing", steps=[["map"], ["bulk", {"within": "Oligodendrocytes"}], ["inter"], ["gene", "C4b"]], shots={"1": "tissue", "2": "samples", "3": "volcano", "4": "samplemap"}),
 ]),
 ("More", [
  dict(id="visium-hd", title="Work with Visium HD", text="Hundreds of thousands of bins and a whole transcriptome.", example="intestine", steps=[["gene", "Muc2"]], shots={"1": "tissue"}, more=[[["set", "Cluster"]], {"2": "tissue"}]),
  dict(id="other-packages", title="Add results from other packages", text="BANKSY, CellCharter, cell2location, CellTypist and more.", example="starmap", steps=[["set", "BANKSY domain"], ["agree", {"a": "BANKSY domain", "b": "CellCharter domain"}]], shots={"1": "tissue", "3": "matrix"}, more=[[["set", "CellCharter domain"]], {"2": "tissue"}]),
  dict(id="figures", title="Export figures and the script", text="Vector figures at journal size, tables and Python code."),
  dict(id="python", title="Use Lumen in Python", text="The same methods in a notebook or on a cluster."),
  dict(id="server", title="Run Lumen on a server or cluster", text="Containers for closed networks, shared servers and many sections."),
  dict(id="reading", title="Read the results with care", text="What each number means and what it cannot show."),
  dict(id="other-tools", title="Lumen and other tools", text="What Lumen is for, and when another tool fits better."),
  dict(id="try-it", title="Test Lumen with us", text="A 20-minute test for labs that want to help."),
  dict(id="licenses", title="Licenses and credits", text="The models, gene lists and data inside Lumen."),
 ]),
]
