"""Versioned column definitions and row checks for peptide assay templates."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Mapping

from .schemas import PeptideDataError


@dataclass(frozen=True)
class AssayField:
    name: str
    label_zh: str
    required: bool
    value_type: str
    description: str
    unit_or_values: str = ""


SAMPLE_FIELDS = (
    AssayField("schema_version", "模式版本", True, "integer", "固定为1。"),
    AssayField("project_id", "项目ID", True, "text", "对应项目档案中的project_id。"),
    AssayField("round_id", "轮次ID", True, "text", "样品所属设计轮次；测试样例使用round_test。"),
    AssayField("candidate_id", "候选ID", True, "text", "必须对应候选登记表中的稳定candidate_id。"),
    AssayField("sample_id", "样品ID", True, "text", "本次合成/收到的具体样品唯一ID；同一候选可有多个样品。"),
    AssayField("synthesis_batch", "合成批次", True, "text", "肽样品的合成批次或供应商批号。"),
    AssayField("sample_lot", "样品分装号", False, "text", "合成批次内的分装/冻融样品标识。"),
    AssayField("purity_percent", "纯度百分比", False, "number", "填写实测纯度；未知时留空，不填估计值。", "%; 0–100"),
    AssayField("mass_confirmation_status", "分子量确认状态", True, "enum", "质量确认结果；状态含义见字段指南。", "confirmed/not_confirmed/not_tested/failed"),
    AssayField("mass_expected_da", "理论分子量(Da)", False, "number", "按该样品的完整化学形式计算的理论平均分子量。", "Da"),
    AssayField("mass_observed_da", "实测分子量(Da)", False, "number", "质谱等方法报告的观测值。", "Da"),
    AssayField("mass_confirmation_file", "质量确认原始文件", False, "path", "相对原始数据根目录的POSIX路径，使用/分隔。"),
    AssayField("storage_condition", "保存条件", False, "text", "如温度、缓冲液、冻融次数；按实验记录填写。"),
    AssayField("notes", "备注", False, "text", "其他样品信息；不要在此覆盖结构化字段。"),
)


MEASUREMENT_FIELDS = (
    AssayField("schema_version", "模式版本", True, "integer", "固定为1。"),
    AssayField("record_id", "测量记录ID", True, "text", "一条独立测量记录的稳定ID；不得用Excel行号。"),
    AssayField("project_id", "项目ID", True, "text", "对应项目档案中的project_id。"),
    AssayField("round_id", "轮次ID", True, "text", "实验对应的设计轮次。"),
    AssayField("candidate_id", "候选ID", True, "text", "对应候选登记表中的candidate_id。"),
    AssayField("sample_id", "样品ID", True, "text", "对应样品登记表；区分不同合成批次/分装。"),
    AssayField("synthesis_batch", "合成批次", True, "text", "实际使用的合成批次。"),
    AssayField("assay_id", "实验批次ID", True, "text", "实验板、SPR运行或成像批次的稳定标识。"),
    AssayField("assay_type", "实验类型", True, "enum", "SPR、FAK磷酸化、划痕、管形成、细胞活性或其他。", "SPR/p_FAK/scratch/tube_formation/cell_viability/other"),
    AssayField("endpoint", "终点", True, "enum", "终点名称；KD、SPR响应、p-FAK比值、划痕闭合、管形成或细胞活性。", "kd/spr_response/p_fak_ratio/scratch_closure/tube_formation/cell_viability/other"),
    AssayField("result_status", "结果状态", True, "enum", "区分数值测量、阴性、未检出、超量程、失败、缺失和待补充。", "measured/negative/not_detected/below_detection/above_range/failed/missing/pending"),
    AssayField("raw_value", "原始数值", False, "number", "保留仪器/分析原始值；未检出、失败、缺失或待测时留空，不能填0。"),
    AssayField("raw_unit", "原始单位", True, "text", "原始数值单位；例如KD用nM，响应可用RU，比例可用ratio。"),
    AssayField("censoring", "量程/删失标记", True, "enum", "none、上下限或未检出标记；不要把未结合写成KD=0。", "none/less_than/greater_than/not_detected/below_detection/above_range"),
    AssayField("lower_limit", "测量下限", False, "number", "检测/拟合范围下限，使用raw_unit。"),
    AssayField("upper_limit", "测量上限", False, "number", "检测/拟合范围上限，使用raw_unit。"),
    AssayField("fit_quality_metric", "拟合质量指标名", False, "text", "例如R2或卡方；记录实际软件所用名称。"),
    AssayField("fit_quality_value", "拟合质量数值", False, "number", "与拟合质量指标名对应的原始数值。"),
    AssayField("fit_error_metric", "拟合误差指标名", False, "text", "例如标准误、置信区间宽度；记录实际定义。"),
    AssayField("fit_error_value", "拟合误差数值", False, "number", "与拟合误差指标名对应的原始数值。"),
    AssayField("receptor_material_id", "受体材料ID", False, "text", "SPR所用受体构建体/批次/固定化表面的材料ID。"),
    AssayField("total_fak_value", "总FAK数值", False, "number", "p-FAK归一化所用的总FAK测量值。"),
    AssayField("total_fak_unit", "总FAK单位", False, "text", "总FAK测量值单位。"),
    AssayField("normalization_method", "归一化方式", False, "text", "例如p-FAK/总FAK；写明计算定义及分母。"),
    AssayField("control_type", "对照类型", False, "enum", "vehicle、positive、negative、untreated、isotype或other。", "vehicle/positive/negative/untreated/isotype/other"),
    AssayField("control_id", "对照记录ID", False, "text", "对照作为单独测量行时，填写该行的record_id。"),
    AssayField("control_value", "对照数值", False, "number", "与该行配对的对照数值；如果使用control_id关联独立对照行，可留空。"),
    AssayField("control_unit", "对照单位", False, "text", "对照数值单位。"),
    AssayField("dose_value", "剂量数值", False, "number", "实验使用浓度/剂量。"),
    AssayField("dose_unit", "剂量单位", False, "text", "例如nM、uM或ug/mL。"),
    AssayField("time_value", "处理时间数值", False, "number", "给药/刺激至读数的时间。"),
    AssayField("time_unit", "处理时间单位", False, "text", "例如min或h。"),
    AssayField("cell_model", "细胞模型", False, "text", "细胞系、原代细胞或其他模型及其来源/批次。"),
    AssayField("condition_id", "条件ID", True, "text", "实验条件的稳定ID；跨重复行保持一致。"),
    AssayField("condition_description", "条件说明", True, "text", "记录培养、刺激、基质、温度等必要条件。"),
    AssayField("bio_rep", "生物学重复编号", False, "integer", "独立生物样本编号；未使用时留空。"),
    AssayField("tech_rep", "技术重复编号", False, "integer", "同一生物样本的技术重复编号；未使用时留空。"),
    AssayField("qc_status", "质控状态", True, "enum", "pending、passed、failed或excluded。", "pending/passed/failed/excluded"),
    AssayField("qc_note", "质控说明", False, "text", "失败或排除时写明原因；保留原始记录。"),
    AssayField("raw_file", "原始数据文件", False, "path", "相对原始数据根目录的POSIX路径，使用/分隔。"),
    AssayField("raw_image_index", "原始图像索引", False, "text", "划痕/管形成等图像的文件名、视野、孔位或页码索引。"),
    AssayField("notes", "备注", False, "text", "其他实验信息；不要在此覆盖结构化字段。"),
)


ENUM_VALUES = {
    "mass_confirmation_status": ("confirmed", "not_confirmed", "not_tested", "failed"),
    "assay_type": ("SPR", "p_FAK", "scratch", "tube_formation", "cell_viability", "other"),
    "endpoint": ("kd", "spr_response", "p_fak_ratio", "scratch_closure", "tube_formation", "cell_viability", "other"),
    "result_status": ("measured", "negative", "not_detected", "below_detection", "above_range", "failed", "missing", "pending"),
    "censoring": ("none", "less_than", "greater_than", "not_detected", "below_detection", "above_range"),
    "control_type": ("vehicle", "positive", "negative", "untreated", "isotype", "other"),
    "qc_status": ("pending", "passed", "failed", "excluded"),
}


SAMPLE_COLUMNS = tuple(item.name for item in SAMPLE_FIELDS)
MEASUREMENT_COLUMNS = tuple(item.name for item in MEASUREMENT_FIELDS)
TEST_ONLY_MARKER = "METHOD DEMO — NOT EXPERIMENTAL DATA"


def example_sample_row() -> dict[str, Any]:
    return {
        "schema_version": 1,
        "project_id": "demo_project",
        "round_id": "round_test",
        "candidate_id": "pep_test_001",
        "sample_id": "sample_test_001",
        "synthesis_batch": "synth_test_001",
        "sample_lot": "lot_test_001",
        "purity_percent": 95.0,
        "mass_confirmation_status": "confirmed",
        "mass_expected_da": 1200.5,
        "mass_observed_da": 1201.0,
        "mass_confirmation_file": "test_only/mass_confirmation.pdf",
        "storage_condition": "test-only example; see file-level warning",
        "notes": TEST_ONLY_MARKER,
    }


def example_measurement_rows() -> list[dict[str, Any]]:
    common = {
        "schema_version": 1,
        "project_id": "demo_project",
        "round_id": "round_test",
        "candidate_id": "pep_test_001",
        "sample_id": "sample_test_001",
        "synthesis_batch": "synth_test_001",
        "bio_rep": 1,
        "tech_rep": 1,
        "qc_status": "passed",
        "notes": TEST_ONLY_MARKER,
    }
    return [
        {
            **common,
            "record_id": "measurement_test_spr_001",
            "assay_id": "assay_test_spr_001",
            "assay_type": "SPR",
            "endpoint": "kd",
            "result_status": "measured",
            "raw_value": 5.0,
            "raw_unit": "nM",
            "censoring": "none",
            "lower_limit": 0.1,
            "upper_limit": 1000.0,
            "fit_quality_metric": "R2",
            "fit_quality_value": 0.99,
            "fit_error_metric": "standard_error",
            "fit_error_value": 0.5,
            "receptor_material_id": "receptor_test_001",
            "condition_id": "condition_test_spr_001",
            "condition_description": "Test-only assay condition; not an experimental result.",
            "raw_file": "test_only/spr_fit.csv",
            "raw_image_index": None,
            "qc_note": "Test-only row.",
        },
        {
            **common,
            "record_id": "measurement_test_fak_001",
            "assay_id": "assay_test_fak_001",
            "assay_type": "p_FAK",
            "endpoint": "p_fak_ratio",
            "result_status": "measured",
            "raw_value": 1.25,
            "raw_unit": "ratio",
            "censoring": "none",
            "lower_limit": None,
            "upper_limit": None,
            "fit_quality_metric": None,
            "fit_quality_value": None,
            "fit_error_metric": None,
            "fit_error_value": None,
            "receptor_material_id": None,
            "total_fak_value": 1000.0,
            "total_fak_unit": "AU",
            "normalization_method": "p-FAK / total FAK",
            "control_type": "vehicle",
            "control_id": None,
            "control_value": 1.0,
            "control_unit": "ratio",
            "dose_value": 10.0,
            "dose_unit": "nM",
            "time_value": 15.0,
            "time_unit": "min",
            "cell_model": "test-only cell model",
            "condition_id": "condition_test_fak_001",
            "condition_description": "Test-only assay condition; not an experimental result.",
            "raw_file": "test_only/phospho_plate.csv",
            "raw_image_index": None,
            "qc_note": "Test-only row.",
        },
        {
            **common,
            "record_id": "measurement_test_scratch_001",
            "assay_id": "assay_test_scratch_001",
            "assay_type": "scratch",
            "endpoint": "scratch_closure",
            "result_status": "measured",
            "raw_value": 20.0,
            "raw_unit": "%",
            "censoring": "none",
            "lower_limit": 0.0,
            "upper_limit": 100.0,
            "fit_quality_metric": None,
            "fit_quality_value": None,
            "fit_error_metric": None,
            "fit_error_value": None,
            "receptor_material_id": None,
            "dose_value": 10.0,
            "dose_unit": "nM",
            "time_value": 24.0,
            "time_unit": "h",
            "cell_model": "test-only cell model",
            "condition_id": "condition_test_scratch_001",
            "condition_description": "Test-only assay condition; not an experimental result.",
            "raw_image_index": "test_image_001.tif#field_1",
            "raw_file": "test_only/scratch_images/test_image_001.tif",
            "qc_note": "Test-only row.",
        },
    ]


def _fail(message: str, field: str, action: str) -> PeptideDataError:
    return PeptideDataError("experiment.qc_failed", message, field_or_candidate=field, next_action=action)


def _blank(value: Any) -> bool:
    return value is None or (isinstance(value, str) and not value.strip())


def _finite_number(value: Any, field: str, *, required: bool = False) -> float | None:
    if _blank(value):
        if required:
            raise _fail(f"{field} is required for this result status.", field, "Enter the measured value or select the matching non-measured result status.")
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
        raise _fail(f"{field} must be a finite number or blank.", field, "Use a numeric value; keep missing and censored observations in result_status/censoring.")
    return float(value)


def validate_assay_row(kind: str, row: Mapping[str, Any]) -> dict[str, Any]:
    """Validate one sample or measurement row without changing its raw values."""
    if kind not in {"sample", "measurement"}:
        raise _fail(f"Unknown assay row kind: {kind!r}.", "kind", "Use 'sample' or 'measurement'.")
    fields = SAMPLE_FIELDS if kind == "sample" else MEASUREMENT_FIELDS
    columns = {item.name for item in fields}
    unknown = set(row) - columns
    if unknown:
        raise _fail(f"Unknown {kind} columns: {sorted(unknown)}.", "columns", "Map every input column explicitly before validation.")
    for item in fields:
        if item.required and _blank(row.get(item.name)):
            raise _fail(f"{item.name} is required.", item.name, "Fill the field or use its documented missing/result status.")
        if item.value_type in {"text", "enum", "path"} and not _blank(row.get(item.name)) and not isinstance(row.get(item.name), str):
            raise _fail(f"{item.name} must be text.", item.name, "Use the documented text value or leave an optional field blank.")
    if type(row.get("schema_version")) is not int or row["schema_version"] != 1:
        raise _fail("schema_version must be integer 1.", "schema_version", "Use the supported v1 assay template.")

    numeric_fields = (
        {"purity_percent", "mass_expected_da", "mass_observed_da"}
        if kind == "sample"
        else {
            "raw_value", "lower_limit", "upper_limit", "fit_quality_value", "fit_error_value",
            "total_fak_value", "control_value", "dose_value", "time_value",
        }
    )
    numbers = {name: _finite_number(row.get(name), name) for name in numeric_fields}

    if kind == "sample":
        status = row.get("mass_confirmation_status")
        if status not in ENUM_VALUES["mass_confirmation_status"]:
            raise _fail("Unknown mass_confirmation_status.", "mass_confirmation_status", "Choose a documented mass-confirmation status.")
        purity = numbers["purity_percent"]
        if purity is not None and not 0 <= purity <= 100:
            raise _fail("purity_percent must be between 0 and 100.", "purity_percent", "Enter a percentage on the 0–100 scale.")
        if status == "confirmed" and (numbers["mass_expected_da"] is None or numbers["mass_observed_da"] is None):
            raise _fail("Confirmed mass requires both expected and observed masses.", "mass_confirmation_status", "Provide both mass values or change the confirmation status.")
        return dict(row)

    for name, allowed in ENUM_VALUES.items():
        if name in {"mass_confirmation_status"}:
            continue
        if not _blank(row.get(name)) and row.get(name) not in allowed:
            raise _fail(f"Unknown {name}: {row.get(name)!r}.", name, f"Choose one of: {', '.join(allowed)}.")
    status = row["result_status"]
    censoring = row["censoring"]
    raw_value = numbers["raw_value"]
    if status in {"measured", "negative"}:
        if raw_value is None or censoring != "none":
            raise _fail("Measured and negative results require a raw value and censoring='none'.", "result_status", "Record the observed value; use not_detected or a limit status when no value was measured.")
    elif status == "not_detected":
        if censoring != "not_detected" or raw_value is not None or numbers["upper_limit"] is None:
            raise _fail("Not-detected results require censoring='not_detected' and a blank raw_value.", "result_status", "Record the detection limit separately; never substitute zero.")
    elif status == "below_detection":
        if censoring not in {"less_than", "below_detection"} or numbers["upper_limit"] is None:
            raise _fail("Below-detection results require a less-than censoring marker.", "censoring", "Use less_than or below_detection and record the applicable limit.")
    elif status == "above_range":
        if censoring not in {"greater_than", "above_range"} or numbers["lower_limit"] is None:
            raise _fail("Above-range results require a greater-than censoring marker.", "censoring", "Use greater_than or above_range and record the applicable limit.")
    elif status in {"failed", "missing", "pending"}:
        if raw_value is not None or censoring != "none":
            raise _fail("Failed, missing, and pending rows must keep raw_value blank and censoring='none'.", "raw_value", "Preserve the reason in qc_note or notes; do not invent a measurement.")
    if status == "failed" and row["qc_status"] != "failed":
        raise _fail("A failed result must have qc_status='failed'.", "qc_status", "Mark the failed assay explicitly and describe the cause.")
    if status in {"missing", "pending"} and row["qc_status"] != "pending":
        raise _fail("Missing and pending results must have qc_status='pending'.", "qc_status", "Keep the record pending until the data gap is resolved.")

    if numbers["lower_limit"] is not None and numbers["upper_limit"] is not None and numbers["lower_limit"] > numbers["upper_limit"]:
        raise _fail("lower_limit cannot exceed upper_limit.", "lower_limit", "Check the recorded range and its units.")
    if row.get("bio_rep") is None and row.get("tech_rep") is None:
        raise _fail("At least one of bio_rep or tech_rep is required.", "bio_rep", "Identify the biological and/or technical replicate for this row.")
    for name in ("bio_rep", "tech_rep"):
        value = row.get(name)
        if value is not None and (type(value) is not int or value < 1):
            raise _fail(f"{name} must be a positive integer or blank.", name, "Use a 1-based replicate number.")

    if row["assay_type"] == "SPR" and _blank(row.get("receptor_material_id")):
        raise _fail("SPR rows require receptor_material_id.", "receptor_material_id", "Record the receptor construct/material and batch used in this run.")
    if row["assay_type"] == "SPR" and row["endpoint"] == "kd" and status == "measured":
        required_fit = ("fit_quality_metric", "fit_quality_value", "fit_error_metric", "fit_error_value", "lower_limit", "upper_limit")
        missing_fit = [name for name in required_fit if _blank(row.get(name))]
        if missing_fit:
            raise _fail(f"Measured SPR KD is missing fit/range fields: {missing_fit}.", missing_fit[0], "Record fit quality, fit error, and measurement range from the analysis output.")
    if row["assay_type"] == "p_FAK" and status in {"measured", "negative"}:
        required_fak = ("total_fak_value", "total_fak_unit", "normalization_method", "control_type", "control_value", "control_unit", "dose_value", "dose_unit", "time_value", "time_unit", "cell_model")
        missing_fak = [name for name in required_fak if _blank(row.get(name))]
        if missing_fak:
            raise _fail(f"p-FAK rows are missing normalization or condition fields: {missing_fak}.", missing_fak[0], "Record total FAK, normalization, control, dose, time, and cell model.")
    return dict(row)


def field_guide(kind: str) -> tuple[AssayField, ...]:
    if kind == "sample":
        return SAMPLE_FIELDS
    if kind == "measurement":
        return MEASUREMENT_FIELDS
    raise _fail(f"Unknown assay row kind: {kind!r}.", "kind", "Use 'sample' or 'measurement'.")
