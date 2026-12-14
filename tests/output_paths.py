"""Read published outputs from the current layout or historical sample folders."""
from pathlib import Path


def published_sample_file(legacy_path):
    """Prefer the shared category folder; accept an existing historical file."""
    legacy = Path(legacy_path)
    sample = legacy.parent.name
    name = legacy.name
    if name in {'selected.fasta', 'selected.oriented.fasta'}:
        name = sample + '.' + name
    category = legacy.parent.parent
    if category.name == 'per_sample':
        category = category.parent
    flat = category / name
    return flat if flat.exists() or not legacy.exists() else legacy


def contig_samples(root):
    category = Path(root) / 'assembly/denovo'
    suffix = '.contigs.fasta'
    paths = list(category.glob('*' + suffix)) + list(category.glob('*/*' + suffix))
    return sorted({path.name[:-len(suffix)] for path in paths})
