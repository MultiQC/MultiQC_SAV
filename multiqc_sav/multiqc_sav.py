import importlib.metadata
import logging

from multiqc import config
from multiqc.utils.util_functions import update_dict

log = logging.getLogger("multiqc")

_SAV_MODULE_ENTRY: dict[str, dict[str, str | list[str]]] = {
    "SAV": {"module_tag": ["DNA", "RNA", "BCL", "Demultiplex"]},
}


def _has_sav_entry(entries: list) -> bool:
    return any(entry == "SAV" or (isinstance(entry, dict) and "SAV" in entry) for entry in entries)


def sav_execution_start() -> None:
    version = importlib.metadata.version("multiqc_sav")
    log.debug(f"Running MultiQC SAV Plugin v{version}")

    log.debug("SAV - Updating config")
    # Register in both module_order (declares module_tag and prevents duplicate search entries)
    # and top_modules (places SAV at the top of the report).
    if not _has_sav_entry(config.module_order):
        config.module_order.append(_SAV_MODULE_ENTRY)
    if not _has_sav_entry(config.top_modules):
        config.top_modules.append("SAV")

    # Disable built-in InterOp module unless the user explicitly requested it
    explicit_modules = {m.lower() for m in (config.run_modules or []) if isinstance(m, str)}
    if "interop" not in explicit_modules and config.avail_modules.pop("interop", None) is not None:
        log.debug("SAV - Disabled built-in interop module")

    # Register shared RunInfo.xml search patterns for SAV and bclconvert
    update_dict(
        config.sp,
        {
            "bclconvert/runinfo": {"fn": "RunInfo.xml", "shared": True},
            "SAV/RunInfo": {"fn": "RunInfo.xml", "shared": True},
        },
    )
