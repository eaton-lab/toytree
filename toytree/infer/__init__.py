#!/usr/bin/env python
# ruff: noqa: F403,E501,D200

"""toytree inference subpackage."""

# methods here will be available at submodule-level (toytree.infer.[method])
from .src.distance.bionj import matrix_to_bionj
from .src.distance.distance_diagnostics import distance_tree_diagnostics
from .src.distance.distance_fit import fit_distance_tree
from .src.distance.neighbor_joining import matrix_to_nj
from .src.distance.sequence_distance import sequence_distance_matrix
from .src.distance.sequence_likelihood import sequence_distance_matrix_ml
from .src.distance.upgma import matrix_to_upgma
from .src.likelihood.sequence_comparison import compare_sequence_models
from .src.likelihood.sequence_profile import profile_sequence_tree_alpha
from .src.likelihood.sequence_tree import fit_sequence_tree, sequence_tree_loglikelihood
from .src.models.nucleotide_model import NucleotideModel
from .src.models.site_rates import SiteRateMixture
from .src.search.sequence_joint_search import search_sequence_tree_joint
from .src.search.sequence_multistart import search_sequence_tree_multistart
from .src.search.sequence_perturb import search_sequence_tree_perturb
from .src.search.sequence_search import search_sequence_tree
from .src.trees.consensus import consensus_features, consensus_tree
from .src.trees.mrp import get_mrp_matrix, mrp_supertree
from .src.workflows.sequence_bootstrap import bootstrap_distance_tree
from .src.workflows.sequence_ml_workflow import (
    bootstrap_likelihood_tree,
    infer_likelihood_tree,
)
from .src.workflows.sequence_workflow import infer_distance_tree

# Deliberate supported surface; source-only experiments are not exported.
__all__ = [
    "NucleotideModel",
    "SiteRateMixture",
    "bootstrap_distance_tree",
    "bootstrap_likelihood_tree",
    "compare_sequence_models",
    "consensus_features",
    "consensus_tree",
    "distance_tree_diagnostics",
    "fit_distance_tree",
    "fit_sequence_tree",
    "get_mrp_matrix",
    "infer_distance_tree",
    "infer_likelihood_tree",
    "matrix_to_bionj",
    "matrix_to_nj",
    "matrix_to_upgma",
    "mrp_supertree",
    "profile_sequence_tree_alpha",
    "search_sequence_tree",
    "search_sequence_tree_joint",
    "search_sequence_tree_multistart",
    "search_sequence_tree_perturb",
    "sequence_distance_matrix",
    "sequence_distance_matrix_ml",
    "sequence_tree_loglikelihood",
]
