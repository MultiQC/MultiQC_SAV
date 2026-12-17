import logging
from collections.abc import Sequence

from multiqc import config
from multiqc.utils.util_functions import update_dict

from multiqc_sav import __version__

log = logging.getLogger("multiqc")

_SAV_MODULE_TAGS: tuple[str, ...] = ("DNA", "RNA", "BCL", "Demultiplex")


def _has_sav_entry(entries: Sequence[object]) -> bool:
    return any(entry == "SAV" or (isinstance(entry, dict) and "SAV" in entry) for entry in entries)


def sav_execution_start() -> None:
    """Register SAV module ordering and shared search patterns before config loading."""
    log.debug(f"Running MultiQC SAV Plugin v{__version__}")

    log.debug("SAV - Updating config")
    # Register in both module_order (declares module_tag and prevents duplicate search entries)
    # and top_modules (places SAV at the top of the report).
    if not _has_sav_entry(config.module_order):
        config.module_order.append({"SAV": {"module_tag": list(_SAV_MODULE_TAGS)}})
    if not _has_sav_entry(config.top_modules):
        config.top_modules.append("SAV")

    # Register shared RunInfo.xml search patterns for SAV and bclconvert
    update_dict(
        config.sp,
        {
            "bclconvert/runinfo": {"fn": "RunInfo.xml", "shared": True},
            "SAV/RunInfo": {"fn": "RunInfo.xml", "shared": True},
        },
    )


def sav_config_loaded() -> None:
    """Exclude MultiQC's built-in interop module on default runs unless SAV is excluded."""
    if config.run_modules:
        return
    excluded_modules = {m.lower() for m in (config.exclude_modules or []) if isinstance(m, str)}
    if "sav" in excluded_modules or "interop" in excluded_modules:
        return
    config.exclude_modules.append("interop")
    log.debug("SAV - Excluded built-in interop module")
