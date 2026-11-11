"""Exact, tested checkpoint source transition for the PCM package relocation.

Do not extend this table without uninterrupted-versus-resumed draw equality.
"""

LEGACY_HASHES = {
    "_pgls_gaussian.py": "7a91c2762e0f95bb85947d68fa7d8b54c8d176ade81cfc2e2710ee58c4cb81b3",
    "_pgls_hierarchical_data.py": "762126a77eba68208bebaa1fc6a5be1ce8fc5b7c161e533da9d146ca2beeea45",
    "_pgls_hierarchical_model.py": "ece83d216cabd544a23b6bb6029650504acec868c17e73cc957da6bf65c2f9ac",
    "_pgls_nonlinear_sampler.py": "aedf9d268adcd709fcaa8e845e90e086e1d7ecd94fb00a7e21e69e106172945c",
    "pgls_curve.py": "67a708edf05decc12a61cb559f4c7126f08b2a4b677ed058cb1a854bf8d675bd",
    "pgls_hierarchical.py": "64f0e9d57d1d73a7921d3c5e7f81bec33a07339ff430540b8759ef19163f248f",
    "pgls_nonlinear_hierarchical.py": "30c785b16e775c10549391b74506b907d4444a16921540be4b206ef2ee148140",
}

RELOCATED_HASHES = {
    "_nonlinear_checkpoint.py": "6900bc6760859b5908b5e08e370af11c43df953c242d77b24a252f780314d8f0",
    "_pgls_gaussian.py": "de43306b91f12d2507c18dc395a9488c6e1fd4d79b218ed512ffce6db10e57af",
    "_pgls_hierarchical_data.py": "94b7efc1dccb2f43655d91538eb4340308f1f9cc2ace3589b14e5747b6774bbe",
    "_pgls_hierarchical_model.py": "1b42644273eb82f4f0c2045379b35dcd9742837e93286b1ae138eebd8c6a257e",
    "_pgls_nonlinear_sampler.py": "aedf9d268adcd709fcaa8e845e90e086e1d7ecd94fb00a7e21e69e106172945c",
    "pgls_curve.py": "bb4554e2a50290feb8714caed14457e0f1d310ab6590f8e871a6b3897be19a89",
    "pgls_hierarchical.py": "16b5952cf166b40968a4bc836eb8ac6afff0c0eef8f019694fdbf2af320b2665",
    "pgls_nonlinear_hierarchical.py": "a1737887e21760a5e1415ff633916c38e1b5c7e32faebf6ebd8609a703d163c4",
}

LEGACY_ENVIRONMENT = {
    "machine": "x86_64",
    "numpy": "1.26.4",
    "pandas": "2.2.2",
    "pyro-ppl": "1.9.2",
    "python": "3.12.4",
    "scipy": "1.14.0",
    "system": "Linux",
    "torch": "2.14.1+cpu",
}
