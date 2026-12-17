# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""OpenVax2: modern end-to-end neoantigen input pipeline feeding Vaxrank."""

from .assemble import (
    AssembledVaxrankInputs,
    assemble_vaxrank_inputs,
    build_vaxrank_command,
    discover_outputs,
    normalize_ensembl_id,
    rollup_gencode_quant_to_gene_tsv,
    rollup_oarfish_gencode_to_gene_tsv,
    run_vaxrank,
)
from .doctor import (
    CheckItem,
    DoctorReport,
    run_doctor,
)
from .intake import (
    IntakeItem,
    IntakeReport,
    classify_clinical_uris,
    detect_vendor_hint,
    extract_uris_from_pdf,
    extract_uris_from_text,
    intake_from_sources,
    repair_wrapped_uris,
)
from .io import (
    DataURI,
    OutputLocation,
    detect_file_format,
    expand_sra_accession,
)
from .planner import (
    PipelineInputs,
    PipelinePlan,
    PipelineStage,
    build_plan,
    tool_inputs_satisfied,
)
from .purity import (
    PURITY_EVIDENCE_SCHEMA,
    PURITY_EVIDENCE_SCHEMA_VERSION,
    CCFSensitivityPoint,
    PurityCCFSensitivity,
    PurityConflict,
    PurityEstimate,
    PurityEvidenceRecord,
    PurityMethod,
    PurityQC,
    PuritySelectionResult,
    PurityUncertainty,
    SourceReceipt,
    SpecimenIdentity,
    compute_ccf_purity_sensitivity,
    detect_purity_conflicts,
    load_purity_evidence_record,
    purity_estimate_from_purple_tsv,
    purity_estimate_from_trufflepig_result,
    save_purity_evidence_record,
    select_purity_for_dna_ccf,
)
from .registry import (
    PRESETS,
    TOOL_RESOURCE_URLS,
    TOOLS,
    VALID_BACKENDS,
    VALID_GENOME_BUILDS,
    VAXRANK_INPUT_TARGETS,
    PresetSpec,
    ToolSpec,
    get_preset,
    get_tool,
    list_presets,
    list_tools,
)
from .runner import (
    PipelineRunResult,
    build_command,
    render_runplz_script,
    run_pipeline,
)
from .version import __version__

__all__ = [
    "PRESETS",
    "PURITY_EVIDENCE_SCHEMA",
    "PURITY_EVIDENCE_SCHEMA_VERSION",
    "TOOLS",
    "TOOL_RESOURCE_URLS",
    "VALID_BACKENDS",
    "VALID_GENOME_BUILDS",
    "VAXRANK_INPUT_TARGETS",
    "AssembledVaxrankInputs",
    "CCFSensitivityPoint",
    "CheckItem",
    "DataURI",
    "DoctorReport",
    "IntakeItem",
    "IntakeReport",
    "OutputLocation",
    "PipelineInputs",
    "PipelinePlan",
    "PipelineRunResult",
    "PipelineStage",
    "PresetSpec",
    "PurityCCFSensitivity",
    "PurityConflict",
    "PurityEstimate",
    "PurityEvidenceRecord",
    "PurityMethod",
    "PurityQC",
    "PuritySelectionResult",
    "PurityUncertainty",
    "SourceReceipt",
    "SpecimenIdentity",
    "ToolSpec",
    "__version__",
    "assemble_vaxrank_inputs",
    "build_command",
    "build_plan",
    "build_vaxrank_command",
    "classify_clinical_uris",
    "compute_ccf_purity_sensitivity",
    "detect_file_format",
    "detect_purity_conflicts",
    "detect_vendor_hint",
    "discover_outputs",
    "expand_sra_accession",
    "extract_uris_from_pdf",
    "extract_uris_from_text",
    "get_preset",
    "get_tool",
    "intake_from_sources",
    "list_presets",
    "list_tools",
    "load_purity_evidence_record",
    "normalize_ensembl_id",
    "purity_estimate_from_purple_tsv",
    "purity_estimate_from_trufflepig_result",
    "render_runplz_script",
    "repair_wrapped_uris",
    "rollup_gencode_quant_to_gene_tsv",
    "rollup_oarfish_gencode_to_gene_tsv",
    "run_doctor",
    "run_pipeline",
    "run_vaxrank",
    "save_purity_evidence_record",
    "select_purity_for_dna_ccf",
    "tool_inputs_satisfied",
]
