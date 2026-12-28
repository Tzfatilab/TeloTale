"""
Processors Package
=================

Processor classes for each workflow stage.

This package provides:
- ProcessorBase: Abstract base class for all processors
- ProcessorResult: Standard result object
- WorkflowContext: Shared dependencies container
- BasecallerProcessor: Dorado basecalling
- DemuxProcessor: Dorado demultiplexing
- NanoTelProcessor: NanoTel telomere analysis
- AlignmentProcessor: verified BAM reuse or explicitly authorized minimap2 alignment
- PostAnalyzer: post-analysis pipeline
"""

from telotale.contracts.stages import ProcessorBase, ProcessorResult, WorkflowContext
from telotale.workflow.stages.basecaller import BasecallerProcessor
from telotale.workflow.stages.demuxer import DemuxProcessor
from telotale.workflow.stages.aligner import AlignmentProcessor
from telotale.workflow.stages.nanotel import NanoTelProcessor
from telotale.workflow.stages.post_analyzer import PostAnalyzer

__all__ = ['ProcessorBase', 'ProcessorResult', 'WorkflowContext',
           'BasecallerProcessor', 'DemuxProcessor', 'AlignmentProcessor',
           'NanoTelProcessor', 'PostAnalyzer']