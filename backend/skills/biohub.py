"""ESM models on the Biohub Platform (biohub.ai), through the official `esm` SDK.

EvolutionaryScale's Forge API moved to Biohub; the SDK still calls some
clients "Forge". Everything here runs remotely, so no model weights are
downloaded (the SDK itself still imports PyTorch for its tensors). Needs
BIOHUB_API_KEY, created at https://biohub.ai/developer-console/api-keys.

Used by the esm_variant_score, esm_sae_features and esm_inverse_folding skills
and, for ESMFold2, by protein_structure. Each function is blocking; the skills
run them with asyncio.to_thread. Masking uses "_" in the sequence, as in the
Biohub cookbook; logits rows are offset by one for the BOS token.
"""

import io
import warnings
from typing import Any, Dict, List, Optional, Tuple

import settings

from .base import SkillError

URL = "https://biohub.ai"
SECRET = "BIOHUB_API_KEY"
KEY_HELP = f"needs {SECRET} in Settings (create one at https://biohub.ai/developer-console/api-keys)"
PACKAGES = {"esm.sdk": "esm>=3.4"}
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
ESMC_MODELS = {"esmc-600m-2024-12": "ESM C 600M", "esmc-6b-2024-12": "ESM C 6B", "esmc-300m-2024-12": "ESM C 300M"}
SAE_MODEL = "esmc-6b-2024-12-sae-layer60-k64-codebook16384"
SAE_BASE = "esmc-6b-2024-12"
ESM3_MODEL = "esm3-open"  # ESM3_MODEL in Settings overrides, e.g. esm3-medium-2024-08
ESMFOLD2_MODEL = "esmfold2-fast-2026-05"
FEATURE_API = URL + "/esm/protein/api/v1alpha1/features/{idx}"  # alpha API, may change
TIMEOUT = 300


def token() -> str:
    key = settings.get_secret(SECRET)
    if not key:
        raise SkillError(KEY_HELP)
    return key


def _ok(result: Any, what: str) -> Any:
    from esm.sdk.api import ESMProteinError

    if isinstance(result, ESMProteinError):
        raise SkillError(f"Biohub {what} failed ({result.error_code}): {result.error_msg}")
    return result


def masked(seq: str, pos: int) -> str:
    """`seq` with residue `pos` (1-based) replaced by the mask."""
    return seq[: pos - 1] + "_" + seq[pos:]


def _log_probs(logits: Any, pos: int) -> Dict[str, float]:
    import torch

    from esm.tokenization import get_esmc_model_tokenizers

    vocab = get_esmc_model_tokenizers().get_vocab()
    row = torch.log_softmax(logits.float().reshape(-1, logits.shape[-1])[pos], dim=-1)  # row 0 is BOS
    return {aa: float(row[vocab[aa]]) for aa in AMINO_ACIDS}


def esmc_log_probs(model: str, seq: str, pos: int) -> Dict[str, float]:
    """log p(aa) at `pos` (1-based) with that residue masked, from ESM C."""
    from esm.sdk import esmc_client
    from esm.sdk.api import ESMProtein, LogitsConfig

    client = esmc_client(model=model, url=URL, token=token(), request_timeout=TIMEOUT)
    tensor = _ok(client.encode(ESMProtein(sequence=masked(seq, pos))), "encode")
    out = _ok(client.logits(tensor, LogitsConfig(sequence=True)), "logits")
    return _log_probs(out.logits.sequence, pos)


def sae_features(seqs: List[str]) -> List[Any]:
    """ESM C 6B sparse-autoencoder activations (layer 60, 16,384 features) per sequence: a residues x features array."""
    from esm.sdk.api import ESMProtein, LogitsConfig, SAEConfig
    from esm.sdk.forge import ESMCForgeInferenceClient

    client = ESMCForgeInferenceClient(model=SAE_BASE, url=URL, token=token(), request_timeout=TIMEOUT)
    out = []
    for seq in seqs:
        tensor = _ok(client.encode(ESMProtein(sequence=seq)), "encode")
        res = _ok(client.logits(tensor, LogitsConfig(sae_config=SAEConfig(models=[SAE_MODEL], normalize_features=True)),
                                return_bytes=False), "SAE features")
        feats = res.sae_outputs[SAE_MODEL]
        feats = feats.to_dense() if getattr(feats, "is_sparse", False) else feats
        out.append(feats.float().reshape(-1, feats.shape[-1]).numpy()[1:-1])  # drop BOS and EOS
    return out


def _chain(pdb: str, lo: int, hi: int) -> Any:
    """Residues lo..hi (1-based, inclusive) of the first chain of a PDB, as an ESMProtein with coordinates."""
    import numpy as np

    from esm.sdk.api import ESMProtein
    from esm.utils.structure.protein_chain import ProteinChain

    chain = ProteinChain.from_pdb(io.StringIO(pdb), chain_id="detect", is_predicted=True)
    keep = np.where((chain.residue_index >= lo) & (chain.residue_index <= hi))[0]
    return ESMProtein.from_protein_chain(chain[keep])


def esm3_log_probs(pdb: Optional[str], seq: str, pos: int, lo: int, hi: int) -> Dict[str, float]:
    """log p(aa) at `pos` from ESM3 with that residue masked, given residues lo..hi of the sequence and,
    when `pdb` is set, their backbone from that structure (structure-conditioned, like inverse folding)."""
    from esm.sdk import client as esm3_client
    from esm.sdk.api import ESMProtein, LogitsConfig

    model = settings.get_secret("ESM3_MODEL") or ESM3_MODEL
    client = esm3_client(model=model, url=URL, token=token(), request_timeout=TIMEOUT)
    window = seq[lo - 1:hi]
    protein = ESMProtein(sequence=masked(window, pos - lo + 1))
    if pdb is not None:
        protein.coordinates = _chain(pdb, lo, hi).coordinates
    tensor = _ok(client.encode(protein), "encode")
    out = _ok(client.logits(tensor, LogitsConfig(sequence=True)), "logits")
    return _log_probs(out.logits.sequence, pos - lo + 1)


def inverse_fold(pdb: str, lo: int, hi: int, samples: int) -> List[str]:
    """Sequences ESM3 designs for the backbone of residues lo..hi."""
    from esm.sdk.api import InverseFoldingConfig
    from esm.sdk.forge import SequenceStructureForgeInferenceClient

    model = settings.get_secret("ESM3_MODEL") or ESM3_MODEL
    client = SequenceStructureForgeInferenceClient(url=URL, model=model, token=token(), request_timeout=TIMEOUT)
    coords = _chain(pdb, lo, hi).coordinates
    return [_ok(client.inverse_fold(coords, InverseFoldingConfig()), "inverse folding").sequence for _ in range(samples)]


def fold(seq: str) -> str:
    """ESMFold2 (fast) structure of `seq` as PDB text, pLDDT in the B-factor column."""
    from esm.sdk import esmfold2_client

    client = esmfold2_client(model=ESMFOLD2_MODEL, url=URL, token=token(), request_timeout=TIMEOUT)
    protein = _ok(client.fold(seq), "ESMFold2")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # "Entity ID not found": irrelevant for one chain
        return protein.to_pdb_string()


def ranked_llr(log_probs: Dict[str, float], ref: str) -> List[Tuple[str, float]]:
    """(substitute, log p(substitute) - log p(ref)) for the 19 substitutes, most damaging first."""
    return sorted(((aa, log_probs[aa] - log_probs[ref]) for aa in AMINO_ACIDS if aa != ref), key=lambda kv: kv[1])
