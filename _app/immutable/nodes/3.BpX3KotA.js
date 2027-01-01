import{$ as e,At as h,D,Dt as r,Et as i,Q as _,U as o,V as s,Y as c,Z as f,et as u,jt as d,l,lt as p,pt as m,v,z as g}from"../chunks/ByVr5j_Y.js";import{a,t}from"../chunks/DGInvBhM.js";import"../chunks/BXnC93uo.js";import"../chunks/BgcRUdtP.js";import"../chunks/D1qVOnS7.js";import{t as y}from"../chunks/CGRWxVTm.js";var b=o(`<meta name="description" content="Gene set enrichment analysis for Gene Ontology (GO) or KEGG pathways using the GOAT algorithm web tool. Online data analysis for your preranked gene list from e.g. proteomics or bulk/scRNAseq gene expression studies"/>`),x=o(`<nav><div style="padding: 4px; margin-left: 20px;"><a><img width="40" height="40" alt="GOAT"/></a></div> <a style="margin-left: 5px;">Home</a> <a style="margin-left: 40px;">GOAT online</a> <a style="margin-left: 40px;">gene ID mapping</a> <a style="margin-left: 40px;" class="active">Documentation</a></nav> <h1>Documentation</h1> <div><h3>Citation</h3> <div><p><i>Koopmans, F. (2024). GOAT: efficient and robust identification of gene set enrichment.
				Communications Biology, 7(1), 744.</i> <br/> <a href="https://doi.org/10.1038/s42003-024-06454-5" target="_blank" rel="nofollow">https://doi.org/10.1038/s42003-024-06454-5</a>. <a href="https://pubmed.ncbi.nlm.nih.gov/38898151" target="_blank" rel="nofollow">PMID: 38898151</a></p></div></div> <div style="margin-top: 50px;"><h3>How do I use this tool?</h3> <div><div>Overview of the GOAT online workflow</div> <div><ol><li class="svelte-1xmjmrw">Input data: the gene list, this is the dataset you want to analyze. Typically a table of
					gene identifiers and their respective effect sizes that indicate an association with some
					experimental condition (e.g. summary statistics from an OMICS-based study). <br/>See
					below for the <a href="#genelist">Expected file format for your dataset</a> (also contains a link to an example
					dataset/gene list)</li> <li class="svelte-1xmjmrw">Select the gene set database to perform enrichment testing on (e.g. the Gene Ontology
					database)</li> <li class="svelte-1xmjmrw">Optionally, adjust the GOAT online settings</li> <li class="svelte-1xmjmrw">run the analysis by clicking "START" ("GOAT analysis" section of the tool)</li> <li class="svelte-1xmjmrw">Download results; an Excel table with all gene set statistics &amp; text file with a
					Methods description for your paper. <br/>See the <a href="#GOATresults">GOAT online output files</a> section below for a detailed description</li> <li class="svelte-1xmjmrw">Use interactive data analysis tools to visualize/interpret results.</li></ol></div> <div>There is a <a href="#Glossary">Glossary</a> at the bottom of this page.</div></div> <br/> <b>Can I use the GOAT algorithm programmatically?</b> <div style="margin-top: 5px;">Yes! We also provide an R package; <a href="https://github.com/ftwkoopmans/goat" target="_blank" rel="nofollow">click here to go to the GitHub page</a></div></div> <div id="genelist" style="margin-top: 50px;"><h3>Expected file format for the input gene list:</h3> <div><ul><li class="svelte-1xmjmrw">File format: either CSV, TSV, or Excel (.xlsx file, data on the first sheet). Note that for
				Excel, the old .xls format is not supported, only .xlsx files work with GOAT online.</li> <li class="svelte-1xmjmrw">Required columns (column names must match exactly)</li> <ol><li class="svelte-1xmjmrw"><b>gene</b>: Human Entrez (NCBI) gene identifiers (integer values)</li> <li class="svelte-1xmjmrw"><b>symbol</b>: gene symbol (at least 2 characters)</li> <li class="svelte-1xmjmrw"><b>effectsize</b>: effect size or log2 foldchange (numeric/decimal values)</li> <li class="svelte-1xmjmrw"><b>pvalue</b>: gene p-values (numeric/decimal values). Use the un-adjusted p-values
					because after multiple comparisons adjustment, there typically are many more ties (e.g.
					p-values set to 1) among adjusted p-values which in turn causes a loss of information</li> <li class="svelte-1xmjmrw"><b>signif</b>: was the adjusted p-value significant? This column should contain boolean
					values (true and false, or 0 and 1). Here one should use the adjusted p-values! While this
					information is NOT used by the GOAT algorithm to identify significant gene sets, flagging
					proteins that are significant in your gene list/dataset will yield useful information in
					the downstream interpretation of your data. For example, in the GOAT result tables, you
					can see for each gene set how many (and which) significant genes are present. <br/></li></ol> <li class="svelte-1xmjmrw">Missing/empty values are not allowed, except for the 'gene' column; rows where this column
				is empty will be ignored/skipped.</li> <li class="svelte-1xmjmrw">Duplicate entries for genes, i.e. multiple rows with the same value in the 'gene' column,
				are reduced to only 1 row; whichever has the lowest p-value (and if there is no p-value
				column, whichever row has the highest absolute effect size).</li> <li class="svelte-1xmjmrw">While you can upload gene lists that only have either an 'effectsize' or 'pvalue' column, it
				is recommended to always include both if this information is available in your dataset
				because both sources of information can be used when sorting/ranking the gene list (e.g.
				when sorting by p-value, effect sizes can be used to break ties, especially for proteins
				with p-value=1).</li></ul></div> <div style="margin-bottom: 20px;"><b>importantly</b>, only Human Entrez (NCBI) gene IDs are supported for now (i.e. values in the
		'gene' column). <br/> We provide a gene ID mapping tool (available through the menu on top of this screen) to easily add
		Entrez gene IDs to your gene lists in case these only contain gene symbols.</div> <div style="margin-bottom: 10px;">Example gene list: <a href="data/example_genelist_Wingo_pmid32424284.xlsx">click here to download</a> the Wingo et al. 2020 dataset in Excel format (<a href="https://pubmed.ncbi.nlm.nih.gov/32424284" target="_blank" rel="nofollow">PMID:32424284</a>). You may use this as an example for preparing your gene list in a format compatible with
		GOAT.</div></div> <div id="GMTgenesets" style="margin-top: 50px;"><h3>Using a custom gene set database</h3> <p>A gene set database prepared in the generic GMT file format can be easily imported into this
		tool. Any compatible GMT file that is stored on your computer can be used with GOAT online by
		using the "upload GMT file" button in the "Gene sets" section of the GOAT online tool.</p> <p>GOAT online only works when the input gene list and gene set database use Entrez Gene
		identifiers, so it is crucial to select the appropriate gene format when downloading a gene set
		database.</p> <p>The MSigDB collection website contains a large number of gene set databases that can be
		downloaded in GMT format and subsequently used in GOAT online; <a href="https://www.gsea-msigdb.org/gsea/msigdb/collections.jsp" target="_blank" rel="nofollow">click here to visit their website</a>. To retrieve files compatible with the GOAT online tool, make sure to download via links
		that are labeled; <u>NCBI (Entrez) Gene IDs</u> (i.e. these are GMT files that contain collections
		of gene sets, with human gene identifiers in NCBI Entrez format).</p> <div>Example gene set databases that can be obtained from MSigDB (there are many more!): <ul><li class="svelte-1xmjmrw">KEGG_MEDICUS: Canonical Pathways gene sets derived from the KEGG MEDICUS pathway database</li> <li class="svelte-1xmjmrw">HPO: Gene sets derived from the Human Phenotype ontology</li> <li class="svelte-1xmjmrw">CP: Canonical pathways. For example, the downloaded file would have a name similar to
				"c2.cp.v2023.2.Hs.entrez.gmt"</li> <li class="svelte-1xmjmrw">C3: regulatory target gene sets. Gene sets representing potential targets of regulation by
				transcription factors or microRNAs</li></ul></div></div> <div id="GOATresults" style="margin-top: 50px;"><h3>GOAT online output files</h3> <p>After the GOAT analysis is done, you can download the results from the "Result summary" section
		of the GOAT online tool.</p> <p>The downloaded ZIP file contains a plain text file that details the exact settings used in GOAT
		online and includes a paragraph that can be used as Methods text in your manuscript (i.e. GOAT
		online version, citation, gene set database that was used, settings for multiple testing
		correction, etcetera).</p> <p>The Download also includes an Excel table that describes all tested gene sets and their
		GOAT-estimated p-values. These results can also be browsed in the online tool: click on "TABLE"
		in the "Data analysis" section.</p> <div>The following list details all columns that are provided in the Excel table. For data that is
		also shown in the "TABLE" section of the online tool, the respective column names are shown
		between brackets: <ul><li class="svelte-1xmjmrw">source: for each gene set this describes the source/domain/classification that was used to
				categorize the gene set in the input gene set database. For example, in the GO database
				possible values for "source" are GO_CC, GO_BP, GO_MF describing the respective ontology
				domains Cellular Component, Biological Process, Molecular Function.</li> <li class="svelte-1xmjmrw">id: the gene set identifier provided by the input gene set database</li> <li class="svelte-1xmjmrw">name [gene set name]: the gene set "name" provided by the input gene set database</li> <li class="svelte-1xmjmrw">ngenes_input: number of (unique) genes in the gene set as provided in the input gene set
				database</li> <li class="svelte-1xmjmrw">ngenes [#genes]: number of genes that overlap between the input gene set and your gene list</li> <li class="svelte-1xmjmrw">ngenes_signif [#signif]: number of genes that overlap between the input gene set and those
				genes that are flagged as 'signif' in your gene list</li> <li class="svelte-1xmjmrw">genes: gene symbols for the top 250 gene constituents (sorted by absolute effect size or
				p-value, whichever was used as 'score_type'). The symbols are retrieved from your input gene
				list.</li> <li class="svelte-1xmjmrw">genes_signif: gene symbols for the top 250 gene constituents that are flagged as 'signif' in
				your input gene list (sorted by absolute effect size or p-value, whichever was used as
				'score_type'). The symbols are retrieved from your input gene list.</li> <li class="svelte-1xmjmrw">zscore: a standardized z-score is computed from gene set p-values + effect size direction
				(up/down) if tested. Importantly, we here return standardized z-scores because the GOAT gene
				set score (mean of gene scores) is relative to the respective gene set-size-matched null
				distributions (a skewed normal)! In contrast, the standardized z-scores are comparable
				between gene sets (as are the p-values). <br/> Negative z-scores are returned for gene sets with score_type 'effectsize_down'. i.e. these are
				gene sets that were explicitly tested for overrepresentation of negative effect size values. Note
				that 'effectsize_abs' and 'pvalue' score types are agnostic to up/down regulation so z-scores
				are always positive in that case.</li> <li class="svelte-1xmjmrw">pvalue [p-value]: GOAT-estimated gene set p-value (as-is)</li> <li class="svelte-1xmjmrw">pvalue_adjust [adj. p-value]: GOAT-estimated gene set p-value, after multiple testing
				corrections (depending on your chosen settings)</li> <li class="svelte-1xmjmrw">signif [signif]: boolean value indicating whether the gene set was significant under your
				specified criteria (type of correction and cutoff value)</li> <li class="svelte-1xmjmrw">score_type [score type]: the values shown here depend on the "gene score type" option that
				you selected in the "GOAT analysis" section of the web tool. If gene sets were tested by
				type "effectsize", then GOAT will test for each gene set whether enrichment is strongest in
				either up- or down-regulation; if "effectsize_up", testing the gene set for enrichment in
				positive gene effect sizes yields a lower (stronger) p-value than testing the gene set in
				the direction of negative gene effect sizes. Gene sets indicated as "effectsize_down" are
				the opposite; their gene constituents are more enriched for negative effect sizes. In case
				any other "gene score type" than "effectsize" was selected, this value will default to the
				configured "gene score type". Note that in the online tool, "effectsize" is abbreviated to
				"ES".</li></ul></div></div> <div style="margin-top: 50px"><h3>Description of the GOAT algorithm</h3> <p>In brief, the Gene set Ordinal Association Test (GOAT) is a parameter-free permutation-based
		algorithm for gene set enrichment analysis. It is easy to use via the online web tool or R
		package, computationally efficient, and the resulting gene set p-values are well calibrated
		under the null hypothesis and invariant to gene set size. Application to various real-world
		proteomics and gene expression studies demonstrates that GOAT consistently identifies more
		significant Gene Ontology terms as compared to alternative methods.</p> <div><img alt="GOAT algorithm"/></div> <div style="padding: 0px 50px 0px 10px;"><ol><li class="svelte-1xmjmrw">Required input is a list of genes and their respective test statistics (p-value/effect
				size), and a gene set database obtained from GO or alternative resources.</li> <li class="svelte-1xmjmrw">Test statistics from the gene list are transformed to gene scores by rank(-pvalue)^2 or
				rank(effect size)^2 depending on user input, i.e. smaller p-values translate to higher gene
				scores. The result is a skewed gene score distribution.</li> <li class="svelte-1xmjmrw">For each gene set size N (number of genes), bootstrapping procedures generate a null
				distribution of gene set scores. This yields a skew-normal distribution for small gene sets
				and converges to a normal distribution for large gene sets.</li> <li class="svelte-1xmjmrw">Gene set significance is determined for each gene set by comparing its score (mean of
				respective gene scores) against a null distribution of the same size (N).</li></ol></div></div> <div style="margin-top: 50px;"><h3>Frequently Asked Questions (FAQ)</h3> <p><i>What if I want to obtain the significant gene sets that also contain at least N "significant
			genes" from my input gene list/dataset?</i> <br/>The output table from this tool contains a column "ngenes_signif", representing the number
		of genes that overlap between the gene set database and those genes that are flagged as 'signif'
		in your gene list. You can use the information in this column for post-hoc filtering.</p> <p><i>How do we future-proof this tool? e.g. prevent it from growing stale/outdated and keep it
			online?</i> <br/>The website is implemented as a fully "static" HTML + Javascript website, so hosting the
		website is trivial; we use GitHub Pages to host it. As long as GitHub is online, so is this
		tool. <br/> <br/>Further, you can always import any gene set collection in GMT format into this web tool.</p> <p><i>Does the web tool yield the same gene set p-values as the R package?</i> <br/>Yes. We validated that the gene set p-values computed by GOAT online and the GOAT R
		package are the same across all OMICS-based datasets that are described in the GOAT manuscript.</p></div> <div style="margin-top: 50px;"><h3>Privacy</h3> <ul><li class="svelte-1xmjmrw">all analyses are performed locally on your computer using client-side Javascript code</li> <li class="svelte-1xmjmrw">your gene list and all analyses thereof remain private; your data does not leave your computer</li> <li class="svelte-1xmjmrw">we do count the number of times this tool is used, anonymously, to gauge its popularity</li></ul></div> <div style="margin-top: 50px;"><h3>Logo</h3> <p>the GOAT logo shown on this website is borrowed from the open-source Noto Emoji Font version
		14.0</p></div> <div id="Glossary" style="margin-top: 50px;"><h3>Glossary</h3> <div><ul><li class="svelte-1xmjmrw">GOAT: Gene set Ordinal Association Test. A parameter-free algorithm for gene set enrichment
				analysis of preranked gene lists.</li> <li class="svelte-1xmjmrw">Gene list: A preranked gene list is here defined as a table of gene identifiers and their
				respective effect sizes and/or p-values that indicate association with some experimental
				condition (e.g. summary statistics from an OMICS-based study)</li> <li class="svelte-1xmjmrw">Gene set: A gene set can be any set of genes of interest; it is typically defined as a set
				of genes that are known members of the same biological pathway, localized to the same
				(sub)cellular compartment, co-expressed under certain conditions or associated with some
				disorder as defined in a gene set database such as GO. In the GOAT R package (and online
				tool) one tests for enrichment of top-ranked genes in the input gene list against each gene
				set from some collection/database</li> <li class="svelte-1xmjmrw">GO: the Gene Ontology database. <i>"The Gene Ontology (GO) knowledgebase is the world’s largest source of information on the
					functions of genes. This knowledge is both human-readable and machine-readable, and is a
					foundation for computational analysis of large-scale molecular biology and genetics
					experiments in biomedical research."</i> Reference: <a href="https://www.geneontology.org" target="_blank" rel="nofollow">www.geneontology.org</a></li> <li class="svelte-1xmjmrw">SynGO: the Synaptic Gene Ontology database. <i>"An evidence-based, expert-curated resource for synapse function and gene enrichment
					studies"</i> Reference: <a href="https://www.syngoportal.org" target="_blank" rel="nofollow">www.syngoportal.org</a></li> <li class="svelte-1xmjmrw">KEGG: Kyoto Encyclopedia of Genes and Genomes. <i>"KEGG is a database resource for understanding high-level functions and utilities of the
					biological system, such as the cell, the organism and the ecosystem, from molecular-level
					information, especially large-scale molecular datasets generated by genome sequencing and
					other high-throughput experimental technologies."</i> Reference: <a href="https://www.genome.jp/kegg/" target="_blank" rel="nofollow">www.genome.jp/kegg/</a>. Note that the easiest way to use KEGG pathways in GOAT online is to download
				respective GMT files from MSigDB, as detailed in the "Using a custom gene set database"
				section of this page.</li> <li class="svelte-1xmjmrw">M&amp;M / Methods: The Materials and Methods section of a (scientific) manuscript, where one
				would typically detail exactly how GOAT was used to generate presented results. Note that
				results from GOAT include ready-made text that can be used for this.</li></ul></div></div>`,1);function S(o,S){r(S,!1);let C=t.url.hostname.endsWith(`github.io`)&&`/goat/`||`/`;l();var w=x();D(`1xmjmrw`,e=>{var h=b();p(()=>{c.title=`GOAT: Gene set Ordinal Association Test - documentation`}),s(e,h)});var T=_(w),E=f(T),n=f(E),O=e(n);d(E);var k=u(E,2),A=u(k,2),j=u(A,2),M=u(j,2);d(T);var N=u(T,14),P=u(f(N),4),F=e(P);h(2),d(N);var I=u(N,2),L=u(f(I),4),R=u(f(L),5);h(2),d(L),h(2),d(I),h(6),m((e,h)=>{v(n,`href`,C),v(O,`src`,e),v(k,`href`,C),v(A,`href`,`${C??``}goat`),v(j,`href`,`${C??``}genemap`),v(M,`href`,`${C??``}docs`),v(F,`src`,h),g(R,`We make annual snapshots of the Gene Ontology database and provide these via both the GOAT
		online website and the R package (which can download these via our GitHub repository). Previous
		releases are kept so you can always reproduce past analyses. The most recent version available
		in GOAT online is ${y[0].label??``}. `)},[()=>a(`android-chrome-192x192.png`),()=>a(`goat_algorithm.png`)]),s(o,w),i()}export{S as component};