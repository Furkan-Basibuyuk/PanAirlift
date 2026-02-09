# AirLift - Graph-to-Graph Alignment Liftover

Accurate graph-to-graph alignment remapping using GraphAligner for maximum accuracy.

## 📦 Installation

### Requirements

```bash
Python 3.7+
GraphAligner
```

### Install GraphAligner

```bash
conda install -c bioconda graphaligner
```

## 🚀 Usage

```bash
python3 airlift.py \
  source.gfa \
  target.gfa \
  input.gaf \
  output.gaf \
  --reads reads.fastq \
  --threads 8
```

### Options

| Option | Description | Default |
|--------|-------------|---------|
| `--reads FILE` | FASTQ/FASTA reads file (required for full accuracy) | None |
| `--threads NUM` | Number of threads | CPU count (max 8) |
| `--kmer SIZE` | K-mer size for indexing | 31 |
| `--min-id FLOAT` | Minimum identity threshold | 0.9 |

## 🔬 Algorithm

### 1. Segment Mapping

Maps segments from source to target graph using:
- **Name matching**: O(1) lookup by segment name
- **Hash matching**: Fast sequence hash comparison
- **Substring search**: Find segments within larger sequences

### 2. Alignment Lifting

For each alignment in the input GAF:
1. Extract path nodes from source graph
2. Map each node to target graph
3. Reconstruct path in target coordinates

### 3. GraphAligner Re-alignment

1. Run GraphAligner on full target graph
2. Compare lifted vs re-aligned scores
3. Keep the better alignment for each read
4. Add new alignments for uncovered segments

## 📊 Output Tags

| Tag | Description |
|-----|-------------|
| `LS:Z:OK` | Successfully lifted |
| `LS:Z:PARTIAL` | Partially lifted |
| `LS:Z:NEW` | New alignment from GraphAligner |
| `LS:Z:BETTER` | GraphAligner found better alignment |
| `LS:Z:MIXED` | Mixed path (old + new segments) |

## 📁 Project Structure

```
Airlift/
├── airlift.py              # Main CLI
├── README.md
└── src/
    ├── io/                 # Input/Output
    │   ├── gfa_parser.py
    │   ├── gaf_handler.py
    │   └── format_detector.py
    ├── mapper/             # Graph mapping
    │   ├── segment_mapper.py
    │   ├── node_mapper.py
    │   └── chain_builder.py
    ├── lifter/             # Alignment lifting
    │   ├── gaf_lifter.py
    │   └── alignment_lifter.py
    └── pipeline/
        └── pipeline.py
```

## 🧪 Example

```bash
python3 airlift.py \
  ecoli-100.gfa \
  ecoli-500.gfa \
  ecoli-100.gaf \
  output.gaf \
  --reads reads.fastq \
  --threads 8
```

Output:
```
======================================================================
FINAL RESULTS (HYBRID MODE)
======================================================================
Original lifted:       3,234
Updated:  81
Pure new alignments:   2,007
Total output:          5,241
======================================================================
```

## 📖 API Usage

```python
from src.io.gfa_parser import parse_gfa_file
from src.io.gaf_handler import GAFReader
from src.mapper.segment_mapper import AdvancedGraphMapper

# Parse graphs
source = parse_gfa_file("source.gfa")
target = parse_gfa_file("target.gfa")

# Create mapper
mapper = AdvancedGraphMapper(source, target)
mappings = mapper.create_all_mappings(min_identity=0.9)
```

## 📚 References

1. Kim et al. "AirLift: A Fast and Comprehensive Technique for Remapping Alignments between Reference Genomes"
2. [GFA Specification](https://github.com/GFA-spec/GFA-spec)
3. [GraphAligner](https://github.com/maickrau/GraphAligner)


