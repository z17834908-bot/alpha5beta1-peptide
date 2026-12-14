from typing import Protocol


class PeptideGenerator(Protocol):
    def generate(self, *, target_sequence: str, target_version: str, output_dir,
                 project_mode: str, input_status: str, **parameters) -> dict: ...
