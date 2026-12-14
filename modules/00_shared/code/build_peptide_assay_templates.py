#!/usr/bin/env python3
"""Build the blank peptide assay templates and a clearly marked test-only workbook."""

from __future__ import annotations

import csv
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from openpyxl import Workbook
from openpyxl.comments import Comment
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.worksheet.datavalidation import DataValidation

from peptide_design.assay_schema import (
    ENUM_VALUES,
    MEASUREMENT_COLUMNS,
    MEASUREMENT_FIELDS,
    SAMPLE_COLUMNS,
    SAMPLE_FIELDS,
    TEST_ONLY_MARKER,
    example_measurement_rows,
    example_sample_row,
    field_guide,
    validate_assay_row,
)


OUTPUT_DIR = ROOT / "templates"
DATA_START_ROW = 3
FORMATTED_ROWS = 202
FONT_NAME = "Arial"
NAVY = "17365D"
BLUE = "D9EAF7"
ORANGE = "FCE4D6"
GRAY = "F2F2F2"
THIN_GRAY = Side(style="thin", color="D9E1F2")


def _write_csv(path: Path, columns: tuple[str, ...], rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="raise")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _add_data_sheet(wb: Workbook, title: str, fields: tuple[Any, ...], rows: list[dict[str, Any]], *, test_only: bool) -> None:
    ws = wb.create_sheet(title)
    fill = PatternFill("solid", fgColor=ORANGE if test_only else BLUE)
    for column, field in enumerate(fields, start=1):
        label = ws.cell(1, column, field.label_zh)
        key = ws.cell(2, column, field.name)
        for cell in (label, key):
            cell.font = Font(name=FONT_NAME, size=10, bold=True, color="FFFFFF" if cell.row == 2 else NAVY)
            cell.fill = fill if cell.row == 1 else PatternFill("solid", fgColor=NAVY)
            cell.alignment = Alignment(vertical="top", wrap_text=True)
            cell.border = Border(bottom=THIN_GRAY)
        comment_text = f"字段：{field.name}\n要求：{'每行必填' if field.required else '可留空'}\n类型：{field.value_type}\n含义：{field.description}"
        if field.unit_or_values:
            comment_text += f"\n单位/可选值：{field.unit_or_values}"
        label.comment = Comment(comment_text, "Peptide assay template")
        key.comment = Comment(comment_text, "Peptide assay template")
        ws.column_dimensions[label.column_letter].width = min(max(len(field.label_zh) * 2.2, 15), 30)

    end_row = DATA_START_ROW + len(rows) - 1 if rows else FORMATTED_ROWS
    if rows:
        for row_index, record in enumerate(rows, start=DATA_START_ROW):
            for column, field in enumerate(fields, start=1):
                cell = ws.cell(row_index, column, record.get(field.name))
                cell.font = Font(name=FONT_NAME, size=10, color="666666" if test_only else "000000")
                cell.alignment = Alignment(vertical="top", wrap_text=True)
    else:
        # Pre-format blank rows only; no sample or measurement values are inserted.
        for row_index in range(DATA_START_ROW, FORMATTED_ROWS + 1):
            for column in range(1, len(fields) + 1):
                ws.cell(row_index, column).font = Font(name=FONT_NAME, size=10)

    for field_name, values in ENUM_VALUES.items():
        column_index = next((i for i, field in enumerate(fields, start=1) if field.name == field_name), None)
        if column_index is None:
            continue
        formula = '"' + ",".join(values) + '"'
        validation = DataValidation(type="list", formula1=formula, allow_blank=True)
        validation.error = "Choose a listed value; use the field guide for its meaning."
        validation.errorTitle = "Unsupported value"
        validation.prompt = "Use one of the documented values."
        validation.promptTitle = "Controlled value"
        ws.add_data_validation(validation)
        validation.add(f"{ws.cell(DATA_START_ROW, column_index).coordinate}:{ws.cell(max(end_row, FORMATTED_ROWS), column_index).coordinate}")

    purity_index = next((i for i, field in enumerate(fields, start=1) if field.name == "purity_percent"), None)
    if purity_index is not None:
        validation = DataValidation(type="decimal", operator="between", formula1="0", formula2="100", allow_blank=True)
        validation.error = "Enter a percentage from 0 through 100, or leave it blank if unknown."
        ws.add_data_validation(validation)
        validation.add(f"{ws.cell(DATA_START_ROW, purity_index).coordinate}:{ws.cell(max(end_row, FORMATTED_ROWS), purity_index).coordinate}")

    ws.freeze_panes = f"A{DATA_START_ROW}"
    ws.auto_filter.ref = f"A2:{ws.cell(2, len(fields)).column_letter}{max(end_row, FORMATTED_ROWS)}"
    ws.sheet_view.showGridLines = False
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.page_setup.fitToWidth = 1
    ws.sheet_properties.tabColor = "ED7D31" if test_only else "4472C4"


def _build_workbook(path: Path, *, test_only: bool) -> None:
    wb = Workbook()
    instructions = wb.active
    instructions.title = "阅读说明"
    instructions.sheet_view.showGridLines = False
    notice = TEST_ONLY_MARKER if test_only else "空白模板 — NOT EXPERIMENTAL DATA"
    instructions.append([notice])
    instructions["A1"].font = Font(name=FONT_NAME, size=14, bold=True, color="9C0006" if test_only else NAVY)
    instructions["A1"].fill = PatternFill("solid", fgColor=ORANGE if test_only else BLUE)
    instructions["A1"].alignment = Alignment(wrap_text=True)
    guidance = [
        "用途：记录候选肽样品、合成批次及每条SPR/功能实验测量。模板不包含实验结论。",
        "样品登记：每个具体样品/合成批次一行；同一candidate_id的不同批次使用不同sample_id。",
        "实验记录：每个终点、条件和生物/技术重复一行；bio_rep与tech_rep可以同时填写。",
        "ID必须与项目候选登记一致；round_id、candidate_id、sample_id、synthesis_batch和assay_id用于追溯。",
        "第一行是中文列名，第二行是机器字段名；CSV模板直接使用机器字段名。",
        "结果状态negative表示有数值的阴性结论；not_detected表示无可报告信号。未检出不得填0。",
        "below_detection和above_range须填写适当的censoring与边界；失败、缺失和待补充的raw_value留空。",
        "SPR需记录receptor_material_id；实测KD另需拟合质量、拟合误差及测量范围。",
        "p_FAK需记录total_fak、归一化定义、对照、剂量、时间和cell_model。",
        "原始文件填相对数据根目录的POSIX路径，使用/分隔；图像索引填写文件、视野或孔位。",
        "空白值表示未知/未提供；不要用0、NA文本或猜测值代替。原始文件和单位不得丢失。",
        "数据状态说明见“状态说明”；列含义见“字段指南”。",
    ]
    for line in guidance:
        instructions.append([line])
    instructions.column_dimensions["A"].width = 120
    for row in instructions.iter_rows(min_row=2):
        row[0].font = Font(name=FONT_NAME, size=10)
        row[0].alignment = Alignment(wrap_text=True, vertical="top")
    instructions.freeze_panes = "A2"

    _add_data_sheet(wb, "样品登记", SAMPLE_FIELDS, [example_sample_row()] if test_only else [], test_only=test_only)
    measurement_rows = example_measurement_rows() if test_only else []
    for row in measurement_rows:
        validate_assay_row("measurement", row)
    _add_data_sheet(wb, "实验记录", MEASUREMENT_FIELDS, measurement_rows, test_only=test_only)

    guide = wb.create_sheet("字段指南")
    guide.append(["数据表", "机器字段名", "中文列名", "每行必填", "类型", "单位/可选值", "含义与填写规则"])
    for kind, fields in (("样品登记", SAMPLE_FIELDS), ("实验记录", MEASUREMENT_FIELDS)):
        for field in fields:
            guide.append([kind, field.name, field.label_zh, "是" if field.required else "否/按状态", field.value_type, field.unit_or_values, field.description])
    for cell in guide[1]:
        cell.font = Font(name=FONT_NAME, bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor=NAVY)
    guide.freeze_panes = "A2"
    guide.auto_filter.ref = guide.dimensions
    guide.sheet_view.showGridLines = False
    for letter, width in {"A": 16, "B": 30, "C": 24, "D": 16, "E": 16, "F": 52, "G": 72}.items():
        guide.column_dimensions[letter].width = width
    for row in guide.iter_rows(min_row=2):
        for cell in row:
            cell.font = Font(name=FONT_NAME, size=10)
            cell.alignment = Alignment(wrap_text=True, vertical="top")

    statuses = wb.create_sheet("状态说明")
    status_rows = [
        ("result_status", "measured", "已有数值测量；raw_value和raw_unit必须填写。"),
        ("result_status", "negative", "按预先定义的判定规则为阴性，但仍保留实测数值；不是缺失，也不代表KD=0。"),
        ("result_status", "not_detected", "未报告可检测信号；数值留空，censoring填not_detected并记录检测限。"),
        ("result_status", "below_detection", "低于检测/定量下限；数值可留空或记录界值，censoring用less_than/below_detection。"),
        ("result_status", "above_range", "高于仪器/拟合范围；censoring用greater_than/above_range并记录边界。"),
        ("result_status", "failed", "该次检测失败；数值留空，qc_status设failed并说明原因。"),
        ("result_status", "missing", "应有数据但未获得；数值留空，说明原因。"),
        ("result_status", "pending", "结果尚待回填；数值留空，qc_status设pending。"),
        ("qc_status", "excluded", "保留记录但不进入汇总；必须填写排除原因。"),
        ("mass_confirmation_status", "not_tested", "未做质量确认；不表示质量合格。"),
    ]
    statuses.append(["字段", "状态", "含义"])
    for row in status_rows:
        statuses.append(list(row))
    for cell in statuses[1]:
        cell.font = Font(name=FONT_NAME, bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor=NAVY)
    statuses.column_dimensions["A"].width = 28
    statuses.column_dimensions["B"].width = 24
    statuses.column_dimensions["C"].width = 105
    statuses.freeze_panes = "A2"
    statuses.auto_filter.ref = statuses.dimensions
    statuses.sheet_view.showGridLines = False
    for row in statuses.iter_rows(min_row=2):
        for cell in row:
            cell.font = Font(name=FONT_NAME, size=10)
            cell.alignment = Alignment(wrap_text=True, vertical="top")

    wb.properties.title = "Peptide assay data template"
    wb.properties.subject = notice
    wb.properties.description = notice
    wb.properties.creator = "Peptide design workflow"
    wb.save(path)


def _write_field_guide(path: Path) -> None:
    lines = [
        "# 肽实验记录模板使用指南",
        "",
        "> 空白模板只包含列名和验证规则，不含实验结果。示例文件的每行都是 `METHOD DEMO — NOT EXPERIMENTAL DATA`，不得当作研究数据。",
        "",
        "## 文件",
        "",
        "- `templates/peptide_assay_template.xlsx`：含空白样品表、实验表、完整字段字典和状态说明。",
        "- `templates/peptide_assay_template_samples.csv`：样品登记空模板，仅含表头。",
        "- `templates/peptide_assay_template_measurements.csv`：实验测量空模板，仅含表头。",
        "- 文件名含 `TEST_ONLY` 的CSV/XLSX：仅用于检查填写和导入流程。",
        "",
        "## 行和ID",
        "",
        "样品表一行对应一个样品/合成批次；同一候选的不同批次使用不同 `sample_id`。实验表一行对应一个终点、条件和重复；`bio_rep` 与 `tech_rep`可同时填写。`assay_id`标识实验批次/运行，`condition_id`标识具体实验条件。候选和轮次必须能在项目记录中找到。",
        "",
        "## 结果状态与缺失值",
        "",
        "| result_status | 填写规则 |",
        "| --- | --- |",
        "| `measured` | 有数值测量；填写 `raw_value` 与 `raw_unit`。 |",
        "| `negative` | 按实验判定规则为阴性，但仍保留实测数值；不等于未检出。 |",
        "| `not_detected` | 没有可报告信号；数值留空、`censoring=not_detected`，填写检测限。不得写0。 |",
        "| `below_detection` | 低于检测/定量下限；用 `less_than` 或 `below_detection` 并保留界限。 |",
        "| `above_range` | 超出仪器/拟合上限；用 `greater_than` 或 `above_range` 并保留界限。 |",
        "| `failed` | 检测失败；数值留空、`qc_status=failed`并说明原因。 |",
        "| `missing` | 预期数据缺失；数值留空并说明原因。 |",
        "| `pending` | 结果尚未返回；数值留空、`qc_status=pending`。 |",
        "",
        "原始值和原始单位必须保留。SPR KD在T22导入时才转换成模式规定的M单位；模板本身不做单位换算。原始文件填相对数据根目录的POSIX路径，使用 `/`。",
        "",
        "## 样品登记字段",
        "",
        "| 字段 | 中文列名 | 必填 | 类型 | 单位/可选值 | 含义 |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for field in field_guide("sample"):
        values = field.unit_or_values.replace("|", "/")
        description = field.description.replace("|", "/")
        lines.append(f"| `{field.name}` | {field.label_zh} | {'是' if field.required else '否'} | {field.value_type} | {values} | {description} |")
    lines.extend(["", "## 实验测量字段", "", "| 字段 | 中文列名 | 必填 | 类型 | 单位/可选值 | 含义 |", "| --- | --- | --- | --- | --- | --- |"])
    for field in field_guide("measurement"):
        values = field.unit_or_values.replace("|", "/")
        description = field.description.replace("|", "/")
        lines.append(f"| `{field.name}` | {field.label_zh} | {'是' if field.required else '否/按状态'} | {field.value_type} | {values} | {description} |")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    sample_example = [validate_assay_row("sample", example_sample_row())]
    measurement_examples = [validate_assay_row("measurement", row) for row in example_measurement_rows()]
    _write_csv(OUTPUT_DIR / "peptide_assay_template_samples.csv", SAMPLE_COLUMNS, [])
    _write_csv(OUTPUT_DIR / "peptide_assay_template_measurements.csv", MEASUREMENT_COLUMNS, [])
    _write_csv(OUTPUT_DIR / "peptide_assay_example_TEST_ONLY_samples.csv", SAMPLE_COLUMNS, sample_example)
    _write_csv(OUTPUT_DIR / "peptide_assay_example_TEST_ONLY_measurements.csv", MEASUREMENT_COLUMNS, measurement_examples)
    _build_workbook(OUTPUT_DIR / "peptide_assay_template.xlsx", test_only=False)
    _build_workbook(OUTPUT_DIR / "peptide_assay_example_TEST_ONLY.xlsx", test_only=True)
    _write_field_guide(ROOT / "docs" / "peptide_assay_template_guide.md")
    print(f"Wrote blank templates and TEST_ONLY examples to {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
