#!/usr/bin/env python3
"""
PanAirLift - Graph-to-Graph Alignment Liftover

Fast and accurate alignment remapping between pangenome graphs.
Supports hybrid mode with GraphAligner for maximum accuracy.

Usage:
    python3 panairlift.py <source.gfa> <target.gfa> <input.gaf> <output.gaf> [options]

Options:
    --reads FILE     FASTQ file for hybrid mode (new segment alignment)
    --threads NUM    Number of threads (default: 8)
    --kmer SIZE      K-mer size for indexing (default: 31)
    --min-id FLOAT   Minimum identity threshold (default: 0.9)

Example:
    python3 panairlift.py old.gfa new.gfa input.gaf output.gaf --reads reads.fq --threads 8
"""

import sys
import os
import subprocess
import tempfile
import multiprocessing
from concurrent.futures import ThreadPoolExecutor, as_completed
import re

# Add src to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'src'))

from core.gfa_parser import parse_gfa_file, GFAGraph
from core.gaf_handler import GAFReader, GAFAlignment
from mapper.segment_mapper import AdvancedGraphMapper, CoordinateMapper

# Global variable for thread count
NUM_THREADS = 4


def find_new_segments(old_graph, new_graph, mappings):
    """Find segments in new graph that don't have mappings from old graph"""
    # Get all segments that are mapped TO in new graph
    mapped_new_segments = set()
    for mapping in mappings.values():
        for region in mapping.regions:
            new_seg = region[0]  # First element is new segment name
            mapped_new_segments.add(new_seg)
    
    # Find segments in new graph not covered by mappings
    new_segments = set(new_graph.segments.keys()) - mapped_new_segments
    return new_segments


def create_new_segments_gfa(new_graph, new_segment_names, output_path):
    """Create a GFA file containing only the new segments"""
    with open(output_path, 'w') as f:
        f.write("H\tVN:Z:1.0\n")
        
        for name in new_segment_names:
            seg = new_graph.segments.get(name)
            if seg and seg.sequence:
                f.write(f"S\t{name}\t{seg.sequence}\n")
        
        # Add links between new segments
        for link in new_graph.links:
            if link.from_segment in new_segment_names or link.to_segment in new_segment_names:
                f.write(f"L\t{link.from_segment}\t{link.from_orient}\t{link.to_segment}\t{link.to_orient}\t{link.overlap}\n")
    
    return output_path


def run_graphaligner(gfa_path, reads_path, output_gaf, threads=None):
    """Run GraphAligner to align reads to graph (multi-threaded)"""
    if threads is None:
        threads = NUM_THREADS
    
    # Find GraphAligner - check multiple locations
    home = os.path.expanduser("~")
    ga_paths = [
        os.path.join(home, "miniconda3/bin/GraphAligner"),
        os.path.join(home, "anaconda3/bin/GraphAligner"),
        "./GraphAligner/bin/GraphAligner",
        "GraphAligner/bin/GraphAligner",
        os.path.join(os.path.dirname(__file__), "GraphAligner/bin/GraphAligner"),
        "GraphAligner",
    ]
    
    aligner_cmd = None
    for path in ga_paths:
        if os.path.exists(path):
            aligner_cmd = path
            break
    
    # Also check PATH
    if not aligner_cmd:
        try:
            result = subprocess.run(["which", "GraphAligner"], capture_output=True, text=True)
            if result.returncode == 0 and result.stdout.strip():
                aligner_cmd = result.stdout.strip()
        except:
            pass
    
    if not aligner_cmd:
        print("  ERROR: GraphAligner not found!")
        print("  Install with: conda install -c bioconda graphaligner")
        return False
    
    # GraphAligner command - QUALITY focused (~2500 alignments)
    cmd = [
        aligner_cmd,
        "-g", gfa_path,
        "-f", reads_path,
        "-a", output_gaf,
        "-x", "vg",                           # variation graph preset
        "-t", str(threads),                   # threads
        "--multimap-score-fraction", "0.7",   # report good multi-mappings (70%+)
        "--min-alignment-score", "50",        # balanced quality threshold
    ]
    
    print(f"  Running GraphAligner: {' '.join(cmd)}")
    
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        
        if result.returncode == 0:
            return True
        else:
            print(f"  GraphAligner error: {result.stderr[:500] if result.stderr else 'Unknown error'}")
            return False
    except subprocess.TimeoutExpired:
        print("  GraphAligner timed out (30 min)")
        return False
    except Exception as e:
        print(f"  GraphAligner failed: {e}")
        return False


def merge_gaf_files(lifted_gaf, new_gaf, output_gaf):
    """Merge lifted GAF with newly aligned GAF"""
    with open(output_gaf, 'w') as f_out:
        # Copy lifted alignments
        with open(lifted_gaf, 'r') as f_lifted:
            for line in f_lifted:
                f_out.write(line)
        
        # Add new alignments (skip header lines)
        if os.path.exists(new_gaf):
            with open(new_gaf, 'r') as f_new:
                for line in f_new:
                    if not line.startswith('#'):
                        # Add tag to indicate this is a new alignment
                        line = line.strip()
                        if line:
                            f_out.write(line + "\tLS:Z:NEW\n")


def run_advanced_lift(source_gfa, target_gfa, input_gaf, output_gaf, 
                      kmer_size=31, min_identity=0.9, reads_file=None, threads=None):
    """
    Advanced GAF lifting with split/merge handling
    Also aligns reads to NEW segments using GraphAligner
    Multi-threaded for better performance
    """
    global NUM_THREADS
    if threads is None:
        threads = min(multiprocessing.cpu_count(), 8)
    NUM_THREADS = threads
    
    print(f"\n{'='*70}")
    print("ADVANCED GAF LIFTING + NEW SEGMENT ALIGNMENT")
    print(f"{'='*70}")
    print(f"Source GFA:   {source_gfa}")
    print(f"Target GFA:   {target_gfa}")
    print(f"Input GAF:    {input_gaf}")
    print(f"Output GAF:   {output_gaf}")
    print(f"K-mer size:   {kmer_size}")
    print(f"Min identity: {min_identity}")
    print(f"Reads file:   {reads_file or 'None (no new alignment)'}")
    print(f"Threads:      {threads}")
    print(f"{'='*70}\n")
    
    # Parse GFAs
    print("Step 1: Parsing GFA files...")
    old_graph = parse_gfa_file(source_gfa, show_progress=False)
    new_graph = parse_gfa_file(target_gfa, show_progress=False)
    print(f"  Source: {len(old_graph.segments)} segments")
    print(f"  Target: {len(new_graph.segments)} segments")
    
    # Create advanced mapper
    print("\nStep 2: Creating advanced mapper with minimizer indexing...")
    mapper = AdvancedGraphMapper(old_graph, new_graph, kmer_size)
    
    print("\nStep 3: Mapping all segments...")
    mappings = mapper.create_all_mappings(min_identity)
    
    # Create coordinate mapper
    coord_mapper = CoordinateMapper(mappings)
    
    # Lift GAF using multi-threading
    print(f"\nStep 4: Lifting GAF alignments (using {threads} threads)...")
    reader = GAFReader(input_gaf, skip_unmapped=True)
    
    # Read all alignments first
    print("  Loading alignments...")
    all_alignments = list(reader)
    total_alignments = len(all_alignments)
    print(f"  Loaded {total_alignments:,} alignments")
    
    stats = {'total': total_alignments, 'ok': 0, 'split': 0, 'partial': 0, 'unmapped': 0}
    
    def lift_single_alignment(aln):
        """Lift a single alignment (thread-safe)"""
        old_nodes = aln.get_path_nodes()
        
        if not old_nodes:
            return None, 'unmapped'
        
        new_nodes = []
        has_split = False
        has_unmapped = False
        total_identity = 0.0
        region_count = 0
        
        for old_node, old_orient in old_nodes:
            mapping = mappings.get(old_node)
            
            if not mapping or mapping.mapping_type == 'unmapped':
                has_unmapped = True
                continue
            
            if mapping.mapping_type == 'split':
                has_split = True
            
            for new_seg, new_start, new_end, old_start, old_end, map_orient, identity in mapping.regions:
                if old_orient == '+':
                    final_orient = map_orient
                else:
                    final_orient = '-' if map_orient == '+' else '+'
                
                new_nodes.append((new_seg, final_orient))
                total_identity += identity
                region_count += 1
        
        # Remove duplicate consecutive nodes
        unique_nodes = []
        for node in new_nodes:
            if not unique_nodes or unique_nodes[-1] != node:
                unique_nodes.append(node)
        new_nodes = unique_nodes
        
        if not new_nodes:
            return None, 'unmapped'
        elif has_unmapped:
            status = 'PARTIAL'
        elif has_split:
            status = 'SPLIT'
        else:
            status = 'OK'
        
        new_path = ''.join(('>' if o == '+' else '<') + n for n, o in new_nodes)
        confidence = total_identity / region_count if region_count > 0 else 0
        
        new_path_start = aln.path_start
        new_path_end = aln.path_end
        
        if len(old_nodes) == 1:
            old_node, _ = old_nodes[0]
            translations = coord_mapper.translate_range(old_node, aln.path_start, aln.path_end)
            if translations:
                _, new_path_start, new_path_end, _ = translations[0]
        
        lifted = GAFAlignment()
        lifted.query_name = aln.query_name
        lifted.query_length = aln.query_length
        lifted.query_start = aln.query_start
        lifted.query_end = aln.query_end
        lifted.strand = aln.strand
        lifted.path = new_path
        lifted.path_length = aln.path_length
        lifted.path_start = new_path_start
        lifted.path_end = new_path_end
        lifted.num_matches = aln.num_matches
        lifted.block_length = aln.block_length
        lifted.mapq = max(0, int(aln.mapq * confidence))
        lifted.tags = aln.tags.copy()
        lifted.tags['LS'] = status
        lifted.tags['LC'] = f"{confidence:.2f}"
        
        return lifted.to_gaf_line(), status.lower()
    
    # Process in parallel batches
    print(f"  Processing {total_alignments:,} alignments in parallel...")
    results = []
    BATCH_SIZE = 500
    
    with ThreadPoolExecutor(max_workers=threads) as executor:
        for batch_start in range(0, total_alignments, BATCH_SIZE):
            batch_end = min(batch_start + BATCH_SIZE, total_alignments)
            batch = all_alignments[batch_start:batch_end]
            
            futures = {executor.submit(lift_single_alignment, aln): i for i, aln in enumerate(batch)}
            batch_results = [None] * len(batch)
            
            for future in as_completed(futures):
                idx = futures[future]
                batch_results[idx] = future.result()
            
            results.extend(batch_results)
            
            if batch_end % 2000 == 0 or batch_end == total_alignments:
                print(f"  Processed {batch_end:,}/{total_alignments:,} alignments...")
    
    # Write results
    print("  Writing lifted alignments...")
    with open(output_gaf, 'w') as f_out:
        f_out.write(f"# Advanced Lifted GAF (Multi-threaded, {threads} threads)\n")
        f_out.write(f"# Source: {input_gaf}\n")
        f_out.write(f"# Method: Direct string matching\n")
        
        for line, status in results:
            if line is not None:
                f_out.write(line + '\n')
                stats[status] += 1
            else:
                stats['unmapped'] += 1
    
    # Summary for lifted alignments
    total = stats['total']
    success = stats['ok'] + stats['split']
    
    print(f"\n{'='*70}")
    print("LIFTED ALIGNMENT RESULTS")
    print(f"{'='*70}")
    print(f"Total alignments:  {total:,}")
    print(f"OK (exact):        {stats['ok']:,}")
    print(f"Split:             {stats['split']:,}")
    print(f"Partial:           {stats['partial']:,}")
    print(f"Unmapped:          {stats['unmapped']:,}")
    print(f"Success rate:      {success/total*100:.1f}%" if total > 0 else "N/A")
    
    # Step 5: HYBRID APPROACH - Compare lifted vs re-aligned, keep the best
    # This maximizes accuracy by:
    # 1. Keeping lifted alignments where they're good enough
    # 2. Using GraphAligner alignments where they're better
    # 3. Adding new alignments for reads not covered by lifting
    new_alignment_count = 0
    mixed_path_count = 0
    replaced_count = 0
    secondary_count = 0
    
    if reads_file and os.path.exists(reads_file):
        print(f"\n{'='*70}")
        print("Step 5: NEW SEGMENT ALIGNMENT")
        print(f"{'='*70}")
        
        # Find new segments for classification
        new_segments = find_new_segments(old_graph, new_graph, mappings)
        old_segment_names = set(old_graph.segments.keys())
        print(f"  Old segments: {len(old_segment_names)}")
        print(f"  New segments: {len(new_segments)}")
        
        with tempfile.NamedTemporaryFile(mode='w', suffix='.gaf', delete=False) as tmp_gaf:
            tmp_gaf_path = tmp_gaf.name
        
        try:
            # Run GraphAligner on FULL target graph
            print(f"  Running GraphAligner on FULL target graph ({len(new_graph.segments)} segments)...")
            if run_graphaligner(target_gfa, reads_file, tmp_gaf_path):
                if os.path.exists(tmp_gaf_path):
                    import re
                    
                    def get_alignment_score(parts):
                        """Extract alignment score from GAF line parts"""
                        # Try to get AS tag (alignment score)
                        for field in parts[12:]:
                            if field.startswith('AS:i:'):
                                return int(field.split(':')[2])
                        # Fallback: use num_matches
                        if len(parts) >= 11:
                            matches = int(parts[9]) if parts[9].isdigit() else 0
                            return matches
                        return 0
                    
                    def get_alignment_identity(parts):
                        """Calculate alignment identity"""
                        if len(parts) >= 11:
                            matches = int(parts[9]) if parts[9].isdigit() else 0
                            block_len = int(parts[10]) if parts[10].isdigit() else 1
                            return matches / block_len if block_len > 0 else 0
                        return 0
                    
                    def get_query_coverage(parts):
                        """Calculate query coverage (how much of read is aligned)"""
                        if len(parts) >= 4:
                            q_len = int(parts[1]) if parts[1].isdigit() else 1
                            q_start = int(parts[2]) if parts[2].isdigit() else 0
                            q_end = int(parts[3]) if parts[3].isdigit() else 0
                            return (q_end - q_start) / q_len if q_len > 0 else 0
                        return 0
                    
                    def get_mapq(parts):
                        """Extract MAPQ score"""
                        if len(parts) >= 12:
                            return int(parts[11]) if parts[11].isdigit() else 0
                        return 0
                    
                    def calculate_composite_score(parts):
                        """
                        Calculate composite score for alignment quality
                        Combines: identity, coverage, MAPQ, alignment score
                        """
                        identity = get_alignment_identity(parts)
                        coverage = get_query_coverage(parts)
                        mapq = get_mapq(parts) / 60.0  # Normalize to 0-1
                        score = get_alignment_score(parts)
                        
                        # Weighted composite: identity most important
                        composite = (
                            identity * 0.4 +      # 40% weight on identity
                            coverage * 0.3 +      # 30% weight on coverage
                            mapq * 0.2 +          # 20% weight on MAPQ
                            min(score / 1000, 1) * 0.1  # 10% weight on raw score
                        )
                        return composite
                    
                    def is_valid_path(path, graph_links):
                        """Check if path segments are connected in graph"""
                        segments = re.findall(r'([><])([^><]+)', path)
                        if len(segments) <= 1:
                            return True
                        
                        for i in range(len(segments) - 1):
                            orient1, seg1 = segments[i]
                            orient2, seg2 = segments[i + 1]
                            
                            # Check if edge exists
                            edge_key = (seg1, '+' if orient1 == '>' else '-', 
                                       seg2, '+' if orient2 == '>' else '-')
                            if edge_key not in graph_links:
                                return False
                        return True
                    
                    # Build graph link index for path validation
                    graph_links = set()
                    for link in new_graph.links:
                        graph_links.add((link.from_segment, link.from_orient,
                                        link.to_segment, link.to_orient))
                    
                    # Build index of lifted alignments with their scores
                    # Key: (query_name, query_start, query_end)
                    lifted_data = {}  # key -> (line, composite, identity, line_num, valid_path)
                    lifted_by_read = {}  # read_name -> list of (path, composite)
                    lifted_paths = set()  # (read_name, path) - to avoid exact duplicates
                    lifted_lines = []
                    invalid_lifted_paths = 0
                    
                    with open(output_gaf, 'r') as f:
                        for line_num, line in enumerate(f):
                            lifted_lines.append(line)
                            if line.strip() and not line.startswith('#'):
                                parts = line.strip().split('\t')
                                if len(parts) >= 12:
                                    key = (parts[0], parts[2], parts[3])
                                    composite = calculate_composite_score(parts)
                                    identity = get_alignment_identity(parts)
                                    path = parts[5]
                                    valid = is_valid_path(path, graph_links)
                                    if not valid:
                                        invalid_lifted_paths += 1
                                    lifted_data[key] = (line.strip(), composite, identity, line_num, valid)
                                    
                                    # Track all lifted paths per read for multi-mapping
                                    read_name = parts[0]
                                    if read_name not in lifted_by_read:
                                        lifted_by_read[read_name] = []
                                    lifted_by_read[read_name].append((path, composite))
                                    lifted_paths.add((read_name, path))
                    
                    print(f"  Lifted alignment regions: {len(lifted_data):,}")
                    if invalid_lifted_paths > 0:
                        print(f"  Invalid path lifted alignments: {invalid_lifted_paths:,}")
                    
                    # Process GraphAligner output - compare with lifted
                    new_alignments = []
                    mixed_alignments = []
                    secondary_alignments = []  # Multi-mappings (different locations for same read)
                    better_alignments = {}  # line_num -> new_line
                    total_from_ga = 0
                    kept_lifted = 0
                    path_validated_replacements = 0
                    duplicates_skipped = 0
                    
                    with open(tmp_gaf_path, 'r') as f:
                        for line in f:
                            if not line.strip() or line.startswith('#'):
                                continue
                            
                            total_from_ga += 1
                            parts = line.strip().split('\t')
                            
                            if len(parts) < 12:
                                continue
                            
                            read_name = parts[0]
                            key = (read_name, parts[2], parts[3])
                            ga_composite = calculate_composite_score(parts)
                            ga_identity = get_alignment_identity(parts)
                            
                            # Extract segments from path
                            path = parts[5]
                            path_segments = set()
                            for match in re.finditer(r'[><]([^><]+)', path):
                                path_segments.add(match.group(1))
                            
                            # Skip exact duplicate paths (same read, same path)
                            if (read_name, path) in lifted_paths:
                                duplicates_skipped += 1
                                continue
                            
                            # Validate GraphAligner path
                            ga_valid_path = is_valid_path(path, graph_links)
                            
                            has_new = bool(path_segments & new_segments)
                            has_old = bool(path_segments & old_segment_names)
                            
                            # Check if we have a lifted alignment for same region
                            if key in lifted_data:
                                lifted_line, lifted_composite, lifted_identity, line_num, lifted_valid = lifted_data[key]
                                
                                # RELAXED COMPARISON - accept more GraphAligner results
                                ga_better = False
                                
                                # Case 1: Lifted path is invalid but GA path is valid -> use GA
                                if not lifted_valid and ga_valid_path:
                                    ga_better = True
                                    path_validated_replacements += 1
                                # Case 2: GA has any improvement
                                elif ga_composite > lifted_composite:
                                    ga_better = True
                                # Case 3: GA uses new segments (important for coverage)
                                elif has_new:
                                    ga_better = True
                                # Case 4: Similar scores but GA path is valid
                                elif ga_valid_path and ga_composite >= lifted_composite - 0.1:
                                    ga_better = True
                                
                                if ga_better:
                                    # GraphAligner found better alignment
                                    tag = "BETTER"
                                    if has_new and has_old:
                                        tag = "BETTER_MIXED"
                                    better_alignments[line_num] = f"{line.strip()}\tLS:Z:{tag}"
                                else:
                                    kept_lifted += 1
                            else:
                                # No lifted alignment for this exact region
                                # Check if this read has ANY lifted alignments (multi-mapping case)
                                if read_name in lifted_by_read:
                                    # This is a secondary alignment (multi-mapping)
                                    if has_new and has_old:
                                        secondary_alignments.append(f"{line.strip()}\tLS:Z:SECONDARY_MIXED")
                                    else:
                                        secondary_alignments.append(f"{line.strip()}\tLS:Z:SECONDARY")
                                else:
                                    # No lifted alignment at all - completely new
                                    if has_new and has_old:
                                        mixed_alignments.append(line.strip())
                                    else:
                                        new_alignments.append(line.strip())
                    print("DEBUG:")
                    replaced_count = len(better_alignments)
                    new_alignment_count = len(new_alignments)
                    mixed_path_count = len(mixed_alignments)
                    secondary_count = len(secondary_alignments)
                    
                    print(f"\n  HYBRID COMPARISON RESULTS (Maximum Coverage Mode):")
                    print(f"  ─────────────────────────────────────────────────")
                    print(f"  Total from GraphAligner: {total_from_ga:,}")
                    print(f"  Duplicates skipped: {duplicates_skipped:,}")
                    print(f"  Kept lifted (good enough): {kept_lifted:,}")
                    print(f"  Replaced with better: {replaced_count:,}")
                    if path_validated_replacements > 0:
                        print(f"    (Path validation fixes: {path_validated_replacements:,})")
                    print(f"  Pure new alignments: {new_alignment_count:,}")
                    print(f"  Mixed path alignments: {mixed_path_count:,}")
                    print(f"  Secondary (multi-map): {secondary_count:,}")
                    
                    # Rewrite output file with replacements
                    with open(output_gaf, 'w') as f_out:
                        for line_num, line in enumerate(lifted_lines):
                            if line_num in better_alignments:
                                f_out.write(better_alignments[line_num] + '\n')
                            else:
                                f_out.write(line)
                        
                        # Add new alignments
                        if new_alignments:
                            f_out.write(f"# Pure new segment alignments ({new_alignment_count})\n")
                            for aln_line in new_alignments:
                                f_out.write(f"{aln_line}\tLS:Z:NEW\n")
                        
                        if mixed_alignments:
                            f_out.write(f"# Mixed path alignments - old+new segments ({mixed_path_count})\n")
                            for aln_line in mixed_alignments:
                                f_out.write(f"{aln_line}\tLS:Z:MIXED\n")
                        
                        if secondary_alignments:
                            f_out.write(f"# Secondary alignments - multi-mappings ({secondary_count})\n")
                            for aln_line in secondary_alignments:
                                f_out.write(f"{aln_line}\n")
            else:
                print("  GraphAligner not available")
                print("  Install: conda install -c bioconda graphaligner")
        finally:
            if os.path.exists(tmp_gaf_path):
                os.unlink(tmp_gaf_path)
    
    # Final summary
    total_new = new_alignment_count + mixed_path_count + secondary_count
    print(f"\n{'='*70}")
    print("FINAL RESULTS (HYBRID MODE - Maximum Coverage)")
    print(f"{'='*70}")
    print(f"Original lifted:       {success:,}")
    print(f"Replaced with better:  {replaced_count:,}")
    print(f"Final lifted:          {success - replaced_count:,}")
    print(f"Pure new alignments:   {new_alignment_count:,}")
    print(f"Mixed path alignments: {mixed_path_count:,}")
    print(f"Secondary (multi-map): {secondary_count:,}")
    print(f"Total output:          {success + total_new:,}")
    print(f"\nOutput: {output_gaf}")
    print(f"{'='*70}\n")
    
    stats['new'] = new_alignment_count
    stats['mixed'] = mixed_path_count
    stats['replaced'] = replaced_count
    return stats


def main():
    if len(sys.argv) < 5:
        print("PanAirLift - Graph-to-Graph Alignment Liftover with GraphAligner")
        print()
        print("High-accuracy hybrid mode: combines fast lifting with GraphAligner re-alignment")
        print()
        print("Usage: python3 panairlift.py <source.gfa> <target.gfa> <input.gaf> <output.gaf> [options]")
        print()
        print("Arguments:")
        print("  source.gfa   Source (old) GFA graph")
        print("  target.gfa   Target (new) GFA graph")
        print("  input.gaf    Input GAF alignments")
        print("  output.gaf   Output lifted GAF")
        print()
        print("Options:")
        print("  --reads FILE     FASTQ/FASTA reads file (required for high accuracy)")
        print("  --threads NUM    Number of threads (default: CPU count, max 8)")
        print("  --kmer SIZE      K-mer size for indexing (default: 31)")
        print("  --min-id FLOAT   Minimum identity threshold (default: 0.9)")
        print()
        print("Example:")
        print("  python3 panairlift.py old.gfa new.gfa input.gaf output.gaf --reads reads.fq --threads 8")
        print()
        print("Accuracy Features:")
        print("  - Composite scoring (identity + coverage + MAPQ)")
        print("  - Path validation (checks graph connectivity)")
        print("  - Stricter GraphAligner parameters")
        sys.exit(1)
    
    source_gfa = sys.argv[1]
    target_gfa = sys.argv[2]
    input_gaf = sys.argv[3]
    output_gaf = sys.argv[4]
    
    # Parse options
    kmer_size = 31
    min_identity = 0.9
    reads_file = None
    threads = None
    
    if '--kmer' in sys.argv:
        idx = sys.argv.index('--kmer')
        kmer_size = int(sys.argv[idx + 1])
    
    if '--min-id' in sys.argv:
        idx = sys.argv.index('--min-id')
        min_identity = float(sys.argv[idx + 1])
    
    if '--reads' in sys.argv:
        idx = sys.argv.index('--reads')
        reads_file = sys.argv[idx + 1]
    
    if '--threads' in sys.argv:
        idx = sys.argv.index('--threads')
        threads = int(sys.argv[idx + 1])
    
    # Validate inputs
    for path, name in [(source_gfa, 'Source GFA'), (target_gfa, 'Target GFA'), (input_gaf, 'Input GAF')]:
        if not os.path.exists(path):
            print(f"Error: {name} not found: {path}")
            sys.exit(1)
    
    if reads_file and not os.path.exists(reads_file):
        print(f"Error: Reads file not found: {reads_file}")
        sys.exit(1)
    
    run_advanced_lift(source_gfa, target_gfa, input_gaf, output_gaf, kmer_size, min_identity, reads_file, threads)


if __name__ == '__main__':
    main()





