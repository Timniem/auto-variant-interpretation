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
from request_log import timed

from .base import SkillError

URL = "https://biohub.ai"
SECRET = "BIOHUB_API_KEY"
KEY_HELP = f"needs {SECRET} in Settings (create one at https://biohub.ai/developer-console/api-keys)"
PACKAGES = {"esm.sdk": "esm>=3.4"}
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
ESMC_MODELS = {"esmc-600m-2024-12": "ESM C 600M", "esmc-6b-2024-12": "ESM C 6B", "esmc-300m-2024-12": "ESM C 300M"}
SAE_MODEL = "esmc-6b-2024-12-sae-layer60-k64-codebook16384"
SAE_BASE = "esmc-6b-2024-12"
ESM3_MODEL = "esm3-open"  # for structure-conditioned scores; open to every Biohub key
ESMFOLD2_MODEL = "esmfold2-fast-2026-05"
# Biohub serves the inverse_fold endpoint only on the larger ESM3 models, and not every key may use them
# (not esm3-open). They are tried in this order; the first that works is remembered. When none does, the
# designs are decoded here from esm3-open's structure-conditioned logits (DECODED), which every key can use.
INVERSE_FOLD_MODELS = ["esm3-medium-2024-08", "esm3-small-2024-08", "esm3-large-2024-03", "esm3-medium-2024-03",
                       "esm3-small-2024-03"]
DECODED = f"{ESM3_MODEL}, decoded from its logits"
DECODE_STEPS = 8  # unmasking rounds, as in the ESM3 README's inverse-folding example (num_steps=8)
DECODE_TEMPERATURE = 0.7
_inverse_fold_model: Optional[str] = None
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


def _call(what: str, model: str, fn: Any, *args: Any, **kwargs: Any) -> Any:
    """Run one SDK call and write it to the request log (the SDK makes the HTTP request itself)."""
    from esm.sdk.api import ESMProteinError

    with timed("POST", f"{URL}/{what}?model={model}", service="biohub") as rec:
        out = fn(*args, **kwargs)
        if isinstance(out, ESMProteinError):
            rec["status"] = out.error_code if isinstance(out.error_code, int) else 500
            rec["error"] = str(out.error_msg)[:300]
        return out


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
    tensor = _ok(_call("encode", model, client.encode, ESMProtein(sequence=masked(seq, pos))), "encode")
    out = _ok(_call("logits", model, client.logits, tensor, LogitsConfig(sequence=True)), "logits")
    return _log_probs(out.logits.sequence, pos)


def sae_features(seqs: List[str]) -> List[Any]:
    """ESM C 6B sparse-autoencoder activations (layer 60, 16,384 features) per sequence: a residues x features array."""
    from esm.sdk.api import ESMProtein, LogitsConfig, SAEConfig
    from esm.sdk.forge import ESMCForgeInferenceClient

    client = ESMCForgeInferenceClient(model=SAE_BASE, url=URL, token=token(), request_timeout=TIMEOUT)
    out = []
    for seq in seqs:
        tensor = _ok(_call("encode", SAE_BASE, client.encode, ESMProtein(sequence=seq)), "encode")
        res = _ok(_call("logits", SAE_MODEL, client.logits, tensor, LogitsConfig(sae_config=SAEConfig(models=[SAE_MODEL], normalize_features=True)),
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

    model = ESM3_MODEL
    client = esm3_client(model=model, url=URL, token=token(), request_timeout=TIMEOUT)
    window = seq[lo - 1:hi]
    protein = ESMProtein(sequence=masked(window, pos - lo + 1))
    if pdb is not None:
        protein.coordinates = _chain(pdb, lo, hi).coordinates
    tensor = _ok(_call("encode", model, client.encode, protein), "encode")
    out = _ok(_call("logits", model, client.logits, tensor, LogitsConfig(sequence=True)), "logits")
    return _log_probs(out.logits.sequence, pos - lo + 1)


def _unsupported(error: Any) -> bool:
    """A Biohub error that means "use another model" rather than a real failure."""
    msg = str(getattr(error, "error_msg", "")).lower()
    return getattr(error, "error_code", None) in (400, 403, 404, 422) and (
        "does not support" in msg or "not supported" in msg or "model" in msg and ("not found" in msg or "unknown" in msg
                                                                                 or "not available" in msg or "access" in msg))


def inverse_fold_models() -> List[str]:
    out: List[str] = []
    for m in [_inverse_fold_model, *INVERSE_FOLD_MODELS]:
        if m and m not in out:
            out.append(m)
    return out


def inverse_fold(pdb: str, lo: int, hi: int, samples: int) -> Tuple[List[str], str]:
    """Sequences ESM3 designs for the backbone of residues lo..hi, and the model that designed them."""
    global _inverse_fold_model
    from esm.sdk.api import ESMProteinError, InverseFoldingConfig
    from esm.sdk.forge import SequenceStructureForgeInferenceClient

    coords = _chain(pdb, lo, hi).coordinates
    if _inverse_fold_model == DECODED:  # this key has no inverse_fold model; don't ask again
        return decode_from_logits(coords, samples), DECODED
    tried: List[str] = []
    for model in inverse_fold_models():
        client = SequenceStructureForgeInferenceClient(url=URL, model=model, token=token(), request_timeout=TIMEOUT)
        first = _call("inverse_fold", model, client.inverse_fold, coords, InverseFoldingConfig())
        if isinstance(first, ESMProteinError) and _unsupported(first):
            tried.append(model)
            continue
        designs = [_ok(first, "inverse folding").sequence]
        designs += [_ok(_call("inverse_fold", model, client.inverse_fold, coords, InverseFoldingConfig()), "inverse folding").sequence for _ in range(samples - 1)]
        _inverse_fold_model = model
        return designs, model
    designs = decode_from_logits(coords, samples)
    _inverse_fold_model = DECODED
    return designs, DECODED


def decode_from_logits(coords: Any, samples: int, steps: int = DECODE_STEPS, temperature: float = DECODE_TEMPERATURE,
                       seed: int = 0) -> List[str]:
    """Inverse folding without the inverse_fold endpoint: start from an all-masked sequence on the backbone and, in
    `steps` rounds, ask esm3-open for the logits and fill the masked positions it is most sure of, sampling each
    residue at `temperature` (ESM3's iterative decoding, run here through the encode and logits calls)."""
    import math
    import random
    from concurrent.futures import ThreadPoolExecutor

    import torch

    from esm.sdk import client as esm3_client
    from esm.sdk.api import ESMProtein, LogitsConfig
    from esm.tokenization import get_esmc_model_tokenizers

    vocab = get_esmc_model_tokenizers().get_vocab()
    aa_ids = torch.tensor([vocab[aa] for aa in AMINO_ACIDS])
    client = esm3_client(model=ESM3_MODEL, url=URL, token=token(), request_timeout=TIMEOUT)
    n = int(coords.shape[0])

    def design(i: int) -> str:
        rng = random.Random(seed + i)
        seq = ["_"] * n
        for step in range(steps):
            masked_at = [j for j, c in enumerate(seq) if c == "_"]
            if not masked_at:
                break
            protein = ESMProtein(sequence="".join(seq))
            protein.coordinates = coords
            tensor = _ok(_call("encode", ESM3_MODEL, client.encode, protein), "encode")
            out = _ok(_call("logits", ESM3_MODEL, client.logits, tensor, LogitsConfig(sequence=True)), "logits")
            logits = out.logits.sequence.float().reshape(-1, out.logits.sequence.shape[-1])[:, aa_ids]  # row 0 is BOS
            probs = torch.softmax(logits / temperature, dim=-1)
            confidence = torch.softmax(logits, dim=-1).max(dim=-1).values
            k = math.ceil(len(masked_at) / (steps - step))
            for j in sorted(masked_at, key=lambda j: -float(confidence[j + 1]))[:k]:
                seq[j] = rng.choices(AMINO_ACIDS, weights=probs[j + 1].tolist())[0]
        return "".join(seq)

    with ThreadPoolExecutor(max_workers=min(4, samples)) as pool:
        return list(pool.map(design, range(samples)))


def fold(seq: str) -> str:
    """ESMFold2 (fast) structure of `seq` as PDB text, pLDDT in the B-factor column."""
    from esm.sdk import esmfold2_client

    client = esmfold2_client(model=ESMFOLD2_MODEL, url=URL, token=token(), request_timeout=TIMEOUT)
    protein = _ok(_call("fold", ESMFOLD2_MODEL, client.fold, seq), "ESMFold2")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # "Entity ID not found": irrelevant for one chain
        return protein.to_pdb_string()


def llr_bars(ranked: List[Tuple[str, float]], ref: str, alt: str) -> List[Dict[str, Any]]:
    """All 20 amino acids for a bars view, most damaging first: the 19 substitutes and the wildtype at LLR 0."""
    items = [(aa, v) for aa, v in ranked if aa != ref] + [(ref, 0.0)]
    items.sort(key=lambda kv: kv[1])
    return [{"label": aa, "value": round(v, 3), "highlight": aa == alt,
             **({"role": "variant"} if aa == alt else {"role": "wildtype"} if aa == ref else {})} for aa, v in items]


def ranked_llr(log_probs: Dict[str, float], ref: str) -> List[Tuple[str, float]]:
    """(substitute, log p(substitute) - log p(ref)) for the 19 substitutes, most damaging first."""
    return sorted(((aa, log_probs[aa] - log_probs[ref]) for aa in AMINO_ACIDS if aa != ref), key=lambda kv: kv[1])
