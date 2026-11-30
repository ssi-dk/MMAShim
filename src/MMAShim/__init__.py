"""Shim between uSymph and MMASeq.

uSymph writes an input JSON describing one sample. The shim selects the MMASeq
species configs for it, runs MMASeq (or nothing, when no config applies), and
writes the post-processed key/value results to an output JSON for uSymph to store.
"""
