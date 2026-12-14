"""Create a local-path manifest for the packaged, previously approved campaign."""

import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model-dir', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--destination', default='configs/campaign.local.json', type=Path)
    args = parser.parse_args()
    bundle = Path(__file__).resolve().parent
    template = bundle / 'records/campaign_manifest_20261112.json'
    manifest = json.loads(template.read_text(encoding='utf-8-sig'))
    model = args.model_dir.resolve()
    if not (model / 'config.json').is_file() or not (model / 'pytorch_model.bin').is_file():
        raise ValueError('Model directory must contain config.json and pytorch_model.bin')
    output = args.output_dir.resolve()
    historical_output = Path(manifest['output_root']).resolve()
    if output == historical_output:
        raise ValueError('Choose a new output directory; preserve the historical campaign')
    if output.is_relative_to(model) or model.is_relative_to(output):
        raise ValueError('Keep the model directory and output directory separate')
    destination = args.destination.resolve()
    if destination.exists():
        raise ValueError(f'Configuration already exists; choose a new destination: {destination}')
    destination.parent.mkdir(parents=True, exist_ok=True)
    manifest.update(
        package_dir=str(bundle),
        model_dir=str(model),
        output_root=str(output),
        approval_record=str(bundle / 'records/decision_freeze_20261112.md'),
    )
    with destination.open('x', encoding='utf-8') as stream:
        json.dump(manifest, stream, ensure_ascii=False, indent=2)
        stream.write('\n')
    print(json.dumps({'manifest': str(destination), 'output_root': str(output),
                      'inference_executed': False}, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
