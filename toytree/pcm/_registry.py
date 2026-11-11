"""Authoritative lazy public exports, with no implementation imports."""

# Keep this mapping explicit so the package-level API remains stable while the
# implementation stays lazy. Each public name has one owning module.
MODULE_EXPORTS = {
    "toytree.pcm.src.discrete.ancestral_conjunctive": [
        "infer_ancestral_states_discrete_conjunctive",
    ],
    "toytree.pcm.src.regression.pgls_nonlinear_hierarchical": [
        "pgls_nonlinear_hierarchical",
        "PCMNonlinearHierarchicalResult",
        "resume_pgls_nonlinear",
    ],
    "toytree.pcm.src.regression.pgls_nonlinear_prediction": [
        "cross_validate_pgls_nonlinear",
        "PCMNonlinearCVResult",
    ],
    "toytree.pcm.src.regression.pgls_curve": [
        "pgls_sigmoid",
        "compare_pgls_shapes",
        "adjust_pgls_comparisons",
        "PCMCurvePGLSResult",
    ],
    "toytree.pcm.src.regression.pgls_threshold": [
        "pgls_threshold",
        "PCMThresholdPGLSResult",
        "PCMThresholdBootstrapResult",
    ],
    "toytree.pcm.src.regression.pgls_hierarchical": [
        "pgls_hierarchical",
        "PCMPGLSHierarchicalResult",
    ],
    "toytree.pcm.src.simulation.sim_pgls_multivariate": ["simulate_pgls_multivariate"],
    "toytree.pcm.src.regression.pgls_multivariate": [
        "pgls_multivariate",
        "PCMMultivariatePGLSResult",
        "PCMPGLSJointTestResult",
    ],
    "toytree.pcm.src.simulation.sim_sequence": ["simulate_sequence_alignment"],
    "toytree.pcm.src.regression.pgls_bayesian": [
        "pgls_bayesian",
        "PCMPGLSBayesianResult",
    ],
    "toytree.pcm.src.threshold._result": ["PCMDiscreteThresholdMCMCFitResult"],
    "toytree.pcm.src.threshold.fit_discrete_threshold_mcmc": [
        "fit_discrete_threshold_mcmc",
        "infer_ancestral_states_discrete_threshold",
    ],
    "toytree.pcm.src.simulation.sim_discrete_threshold": [
        "simulate_discrete_threshold_trait"
    ],
    "toytree.pcm.src.continuous.fit_multivariate_continuous_ml": [
        "PCMMultivariateContinuousMLFitResult",
        "fit_multivariate_continuous_ml",
        "infer_ancestral_states_multivariate_continuous_ml",
    ],
    "toytree.pcm.src.simulation.sim_discrete_correlated": [
        "simulate_discrete_correlated_trait"
    ],
    "toytree.pcm.src.discrete.fit_discrete_correlated_ctmc": [
        "PCMDiscreteCorrelatedCTMCFitResult",
        "fit_discrete_correlated_ctmc",
        "infer_ancestral_states_discrete_correlated_ctmc",
    ],
    "toytree.pcm.src.continuous.fit_continuous_regime_ml": [
        "PCMContinuousRegimeMLFitResult",
        "fit_continuous_regime_ml",
        "infer_ancestral_states_continuous_regime_ml",
    ],
    "toytree.pcm.src.simulation.sim_discrete_hidden": [
        "simulate_discrete_hidden_trait"
    ],
    "toytree.pcm.src.discrete.fit_discrete_hidden_ctmc": [
        "PCMDiscreteHiddenCTMCFitResult",
        "fit_discrete_hidden_ctmc",
        "infer_ancestral_states_discrete_hidden_ctmc",
    ],
    "toytree.pcm.src.parsimony.parsimony": ["consistency_and_retention_indices"],
    "toytree.pcm.src.regression.pgls_anova": ["pgls_anova", "PCMPGLSAnovaResult"],
    "toytree.pcm.src.diversification.diversification": [
        "get_tip_level_diversification",
        "get_equal_splits",
    ],
    "toytree.pcm.src.diversification.red": [
        "get_relative_evolutionary_divergence",
    ],
    "toytree.pcm.src.regression.pglm": [
        "PCMPGLMResult",
        "PCMPGLMPruningModel",
        "pglm",
    ],
    "toytree.pcm.src.regression.pgls": [
        "PCMPGLSResult",
        "PCMPGLSPruningModel",
        "pgls",
    ],
    "toytree.pcm.src.regression.pgls_infer": [
        "infer_node_states_pgls",
    ],
    "toytree.pcm.src.simulation.sim_continuous": [
        "simulate_continuous_trait",
    ],
    "toytree.pcm.src.simulation.sim_continuous_mvn": [
        "simulate_multivariate_continuous_trait",
    ],
    "toytree.pcm.src.discrete.markov_model": ["get_markov_model"],
    "toytree.pcm.src.simulation.sim_discrete": [
        "simulate_discrete_trait",
    ],
    "toytree.pcm.src.simulation.sim_pglm": [
        "simulate_pglm_trait",
    ],
    "toytree.pcm.src.simulation.sim_pgls": [
        "simulate_pgls_trait",
    ],
    "toytree.pcm.src.simulation.sim_stochastic_mapping": [
        "PCMStochasticMapResult",
        "simulate_stochastic_map",
    ],
    "toytree.pcm.src._shared.aic_table": [
        "PCMModelResult",
        "aic_table",
    ],
    "toytree.pcm.src.discrete.fit_discrete_ctmc": [
        "PCMDiscreteCTMCFitResult",
        "fit_discrete_ctmc",
        "infer_ancestral_states_discrete_ctmc",
    ],
    "toytree.pcm.src.continuous.fit_continuous_ml": [
        "fit_continuous_ml",
        "infer_ancestral_states_continuous_ml",
        "PCMContinuousMLModelFit",
        "PCMContinuousMLFitResult",
    ],
    "toytree.pcm.src.regression.pgls_matrix": [
        "pgls_matrix",
    ],
    "toytree.pcm.src.signal.phylosignal_k": [
        "phylogenetic_signal_k",
    ],
    "toytree.pcm.src.signal.phylosignal_lambda": [
        "phylogenetic_signal_lambda",
    ],
    "toytree.pcm.src.continuous.pic": [
        "get_phylogenetic_independent_contrasts",
        "get_ancestral_states_pic",
    ],
    "toytree.pcm.src._shared.vcv": [
        "get_vcv_matrix_from_tree",
        "get_corr_matrix_from_tree",
        "get_distance_matrix_from_vcv_matrix",
        "get_tree_from_vcv_matrix",
    ],
}
