"""Integration of ATAC-seq accessibility with H3K27ac ChIP-seq enrichment.

The package is organised by pipeline stage:

===================  =====================================================
:mod:`epi.peaks`     nf-core output to count matrices and peak BED files
:mod:`epi.deseq2`    the R differential test, invoked as a subprocess
:mod:`epi.overlaps`  classifying and collapsing overlapping peak pairs
:mod:`epi.annotation`  transcript start sites and nearest-gene assignment
:mod:`epi.regions`   promoter/distal breakdowns and the association test
:mod:`epi.genes`     gene-level summaries of the coordinated peaks
:mod:`epi.enrichment`  matched gene sets and g:Profiler queries
===================  =====================================================

:mod:`epi.tables` holds the shared table reading and validation helpers, and
:mod:`epi.cli` exposes every stage as an ``epi`` subcommand.
"""

__version__ = "0.2.0"
