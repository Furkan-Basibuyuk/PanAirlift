#!/usr/bin/env python3
"""
Advanced Graph Mapper - Handles complex mapping scenarios:
1. Different assemblies (completely different node structures)
2. Node split/merge (one node becomes many or vice versa)
3. Structural variants (graph topology changes)

Uses direct string matching for maximum speed.
Falls back to substring search when needed.
"""

from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Tuple

# Pre-computed complement table for fast reverse complement
COMPLEMENT = str.maketrans('ATGCN', 'TACGN')


@dataclass
class SegmentMapping:
    """Mapping of an old segment to new graph positions"""
    old_segment: str
    old_length: int
    
    # List of regions in new graph that this segment maps to
    # Each tuple: (new_segment, new_start, new_end, old_start, old_end, orientation, identity)
    regions: List[Tuple] = field(default_factory=list)
    
    # Is this a simple 1:1 mapping?
    is_simple: bool = True
    
    # Mapping type: 'exact', 'split', 'merge', 'partial', 'unmapped'
    mapping_type: str = 'exact'
    
    def add_region(self, new_seg, new_start, new_end, old_start, old_end, orient='+', identity=1.0):
        """Add a mapped region"""
        self.regions.append((new_seg, new_start, new_end, old_start, old_end, orient, identity))
        if len(self.regions) > 1:
            self.is_simple = False
            self.mapping_type = 'split'
    
    def get_new_segment_for_position(self, old_pos):
        """Find which new segment contains a given position in old segment"""
        for new_seg, new_start, new_end, old_start, old_end, orient, identity in self.regions:
            if old_start <= old_pos < old_end:
                # Calculate position in new segment
                offset = old_pos - old_start
                if orient == '+':
                    new_pos = new_start + offset
                else:
                    new_pos = new_end - offset - 1
                return new_seg, new_pos, orient
        return None, None, None
    
    def __repr__(self):
        return f"SegmentMapping({self.old_segment} -> {len(self.regions)} regions, type={self.mapping_type})"


class AdvancedGraphMapper:
    """
    Advanced mapper that handles:
    - Node splits (1 old -> many new)
    - Node merges (many old -> 1 new)
    - Partial matches
    - Completely different assemblies
    """
    
    def __init__(self, old_graph, new_graph, kmer_size=31):
        """
        Initialize advanced mapper
        
        Args:
            old_graph: Source GFAGraph
            new_graph: Target GFAGraph
            kmer_size: K-mer size for indexing (default 31, used for fallback)
        """
        self.old_graph = old_graph
        self.new_graph = new_graph
        self.kmer_size = kmer_size
        
        # Segment mappings
        self.segment_mappings: Dict[str, SegmentMapping] = {}
        
        # Build indexes for fast lookup
        self._build_indexes()
    
    def _build_indexes(self):
        """Build simple indexes for fast segment lookup"""
        print("Building indexes for target graph...")
        
        # Index 1: Name-based lookup (for segments with same names)
        self.name_index: Dict[str, str] = {}  # name -> name (identity)
        
        # Index 2: Sequence hash lookup (for exact sequence matches)
        self.seq_hash_index: Dict[int, List[str]] = defaultdict(list)  # hash -> [segment names]
        
        # Index 3: All sequences for substring search (fallback)
        self.all_sequences: Dict[str, str] = {}  # name -> sequence
        
        for name, seg in self.new_graph.segments.items():
            self.name_index[name] = name
            
            if seg.sequence:
                seq = seg.sequence.upper()
                self.all_sequences[name] = seq
                # Use hash of sequence for quick lookup
                seq_hash = hash(seq)
                self.seq_hash_index[seq_hash].append(name)
        
        print(f"  Indexed {len(self.new_graph.segments)} segments")
    
    @staticmethod
    def _reverse_complement(seq):
        """Get reverse complement of DNA sequence (optimized)"""
        return seq.translate(COMPLEMENT)[::-1]
    
    def map_segment_to_graph(self, old_name, min_identity=0.9, min_anchor_count=3):
        """
        Map an old segment to the new graph using direct string matching
        
        Priority:
        1. Same name exists in new graph -> exact match
        2. Same sequence exists -> exact match  
        3. Sequence is substring of new segment -> contained match
        4. New segment is substring of old -> split match
        
        Args:
            old_name: Name of old segment
            min_identity: Minimum sequence identity (for partial matches)
            min_anchor_count: Unused, kept for compatibility
            
        Returns:
            SegmentMapping object
        """
        old_seg = self.old_graph.segments.get(old_name)
        if not old_seg or not old_seg.sequence:
            return SegmentMapping(old_name, 0, mapping_type='unmapped')
        
        mapping = SegmentMapping(old_name, old_seg.length)
        old_seq = old_seg.sequence.upper()
        old_seq_rc = self._reverse_complement(old_seq)
        
        # Strategy 1: Check if same name exists in new graph
        if old_name in self.name_index:
            new_seg = self.new_graph.segments.get(old_name)
            if new_seg and new_seg.sequence:
                new_seq = new_seg.sequence.upper()
                if old_seq == new_seq:
                    # Perfect match by name and sequence!
                    mapping.add_region(old_name, 0, len(new_seq), 0, len(old_seq), '+', 1.0)
                    mapping.mapping_type = 'exact'
                    return mapping
                elif old_seq_rc == new_seq:
                    # Reverse complement match
                    mapping.add_region(old_name, 0, len(new_seq), 0, len(old_seq), '-', 1.0)
                    mapping.mapping_type = 'exact'
                    return mapping
        
        # Strategy 2: Check sequence hash for exact match with different name
        seq_hash = hash(old_seq)
        seq_hash_rc = hash(old_seq_rc)
        
        if seq_hash in self.seq_hash_index:
            for new_name in self.seq_hash_index[seq_hash]:
                if self.all_sequences.get(new_name) == old_seq:
                    mapping.add_region(new_name, 0, len(old_seq), 0, len(old_seq), '+', 1.0)
                    mapping.mapping_type = 'exact'
                    return mapping
        
        if seq_hash_rc in self.seq_hash_index:
            for new_name in self.seq_hash_index[seq_hash_rc]:
                if self.all_sequences.get(new_name) == old_seq_rc:
                    mapping.add_region(new_name, 0, len(old_seq), 0, len(old_seq), '-', 1.0)
                    mapping.mapping_type = 'exact'
                    return mapping
        
        # Strategy 3: Substring search (old sequence contained in new)
        # Only search if sequence is reasonably short
        if len(old_seq) <= 10000:
            for new_name, new_seq in self.all_sequences.items():
                # Forward search
                pos = new_seq.find(old_seq)
                if pos >= 0:
                    mapping.add_region(new_name, pos, pos + len(old_seq), 0, len(old_seq), '+', 1.0)
                    mapping.mapping_type = 'exact'
                    return mapping
                
                # Reverse complement search
                pos = new_seq.find(old_seq_rc)
                if pos >= 0:
                    mapping.add_region(new_name, pos, pos + len(old_seq_rc), 0, len(old_seq), '-', 1.0)
                    mapping.mapping_type = 'exact'
                    return mapping
        
        # Strategy 4: Check if new segments are substrings of old (split scenario)
        # This handles cases where old segment was split into multiple new segments
        found_regions = []
        for new_name, new_seq in self.all_sequences.items():
            if len(new_seq) < 50:  # Skip very short segments
                continue
            
            # Check if new segment is contained in old
            pos = old_seq.find(new_seq)
            if pos >= 0:
                found_regions.append((new_name, 0, len(new_seq), pos, pos + len(new_seq), '+', 1.0))
                continue
            
            # Check reverse complement
            pos = old_seq.find(self._reverse_complement(new_seq))
            if pos >= 0:
                found_regions.append((new_name, 0, len(new_seq), pos, pos + len(new_seq), '-', 1.0))
        
        if found_regions:
            # Sort by position in old sequence
            found_regions.sort(key=lambda x: x[3])
            
            # Add non-overlapping regions
            last_end = 0
            for region in found_regions:
                if region[3] >= last_end:  # No overlap
                    mapping.add_region(*region)
                    last_end = region[4]
            
            if mapping.regions:
                total_coverage = sum(r[4] - r[3] for r in mapping.regions)
                coverage_ratio = total_coverage / len(old_seq)
                
                if coverage_ratio >= 0.9:
                    mapping.mapping_type = 'split' if len(mapping.regions) > 1 else 'exact'
                else:
                    mapping.mapping_type = 'partial'
                return mapping
        
        # No match found
        mapping.mapping_type = 'unmapped'
        return mapping
    
    def create_all_mappings(self, min_identity=0.9, show_progress=True):
        """
        Create mappings for all old segments (optimized with minimizers)
        
        Args:
            min_identity: Minimum sequence identity
            show_progress: Show progress
            
        Returns:
            Dict of segment mappings
        """
        print(f"\nCreating segment mappings (min_identity={min_identity})...")
        
        total = len(self.old_graph.segments)
        processed = 0
        
        stats = {'exact': 0, 'split': 0, 'partial': 0, 'unmapped': 0}
        
        for old_name in self.old_graph.segments:
            mapping = self.map_segment_to_graph(old_name, min_identity)
            self.segment_mappings[old_name] = mapping
            stats[mapping.mapping_type] += 1
            
            processed += 1
            if show_progress and processed % 100 == 0:
                print(f"  {processed}/{total} segments mapped...")
        
        print(f"\nMapping summary:")
        print(f"  Exact matches: {stats['exact']}")
        print(f"  Split mappings: {stats['split']}")
        print(f"  Partial mappings: {stats['partial']}")
        print(f"  Unmapped: {stats['unmapped']}")
        
        return self.segment_mappings
    
    def translate_position(self, old_segment, old_position):
        """
        Translate a position from old graph to new graph
        
        Args:
            old_segment: Name of old segment
            old_position: Position in old segment
            
        Returns:
            Tuple of (new_segment, new_position, orientation) or (None, None, None)
        """
        mapping = self.segment_mappings.get(old_segment)
        if not mapping:
            return None, None, None
        
        return mapping.get_new_segment_for_position(old_position)
    
    def translate_path(self, old_path_nodes, old_path_start, old_path_end):
        """
        Translate a path from old graph to new graph
        
        Args:
            old_path_nodes: List of (node_name, orientation) tuples
            old_path_start: Start position in path
            old_path_end: End position in path
            
        Returns:
            Tuple of (new_path_nodes, new_start, new_end, status)
        """
        if len(old_path_nodes) == 0:
            return [], 0, 0, 'unmapped'
        
        new_path_nodes = []
        current_offset = 0
        
        for old_node, old_orient in old_path_nodes:
            mapping = self.segment_mappings.get(old_node)
            
            if not mapping or mapping.mapping_type == 'unmapped':
                return [], 0, 0, 'unmapped'
            
            # Get regions that this part of the path maps to
            for new_seg, new_start, new_end, map_old_start, map_old_end, map_orient, _ in mapping.regions:
                # Combine orientations
                if old_orient == map_orient:
                    final_orient = '+'
                else:
                    final_orient = '-'
                
                new_path_nodes.append((new_seg, final_orient))
        
        if not new_path_nodes:
            return [], 0, 0, 'unmapped'
        
        # Determine status
        has_split = any(self.segment_mappings[n].mapping_type == 'split' 
                       for n, _ in old_path_nodes if n in self.segment_mappings)
        
        if has_split:
            status = 'split'
        else:
            status = 'ok'
        
        # For now, keep original coordinates (more sophisticated translation later)
        return new_path_nodes, old_path_start, old_path_end, status


class IntervalTree:
    """Simple interval tree for coordinate mapping"""
    
    def __init__(self):
        self.intervals = []  # List of (start, end, data)
    
    def add(self, start, end, data):
        """Add an interval"""
        self.intervals.append((start, end, data))
    
    def build(self):
        """Sort intervals for binary search"""
        self.intervals.sort(key=lambda x: x[0])
    
    def query(self, position):
        """Find all intervals containing a position"""
        results = []
        for start, end, data in self.intervals:
            if start <= position < end:
                results.append(data)
        return results
    
    def query_range(self, qstart, qend):
        """Find all intervals overlapping a range"""
        results = []
        for start, end, data in self.intervals:
            if not (end <= qstart or start >= qend):  # Overlaps
                results.append(data)
        return results


class CoordinateMapper:
    """
    Maps coordinates between old and new graphs using interval trees
    """
    
    def __init__(self, segment_mappings: Dict[str, SegmentMapping]):
        """
        Initialize coordinate mapper
        
        Args:
            segment_mappings: Dict of SegmentMapping objects
        """
        self.segment_mappings = segment_mappings
        
        # Build interval trees for each old segment
        self.interval_trees: Dict[str, IntervalTree] = {}
        self._build_interval_trees()
    
    def _build_interval_trees(self):
        """Build interval trees from segment mappings"""
        for old_name, mapping in self.segment_mappings.items():
            tree = IntervalTree()
            
            for new_seg, new_start, new_end, old_start, old_end, orient, identity in mapping.regions:
                tree.add(old_start, old_end, {
                    'new_segment': new_seg,
                    'new_start': new_start,
                    'new_end': new_end,
                    'old_start': old_start,
                    'old_end': old_end,
                    'orientation': orient,
                    'identity': identity
                })
            
            tree.build()
            self.interval_trees[old_name] = tree
    
    def translate(self, old_segment, old_position):
        """
        Translate a single position
        
        Returns:
            List of possible translations (new_segment, new_position, orientation)
        """
        tree = self.interval_trees.get(old_segment)
        if not tree:
            return []
        
        results = []
        for interval in tree.query(old_position):
            offset = old_position - interval['old_start']
            
            if interval['orientation'] == '+':
                new_pos = interval['new_start'] + offset
            else:
                new_pos = interval['new_end'] - offset - 1
            
            results.append((interval['new_segment'], new_pos, interval['orientation']))
        
        return results
    
    def translate_range(self, old_segment, old_start, old_end):
        """
        Translate a coordinate range
        
        Returns:
            List of (new_segment, new_start, new_end, orientation) tuples
        """
        tree = self.interval_trees.get(old_segment)
        if not tree:
            return []
        
        results = []
        for interval in tree.query_range(old_start, old_end):
            # Calculate overlap
            overlap_start = max(old_start, interval['old_start'])
            overlap_end = min(old_end, interval['old_end'])
            
            # Translate to new coordinates
            if interval['orientation'] == '+':
                offset_start = overlap_start - interval['old_start']
                offset_end = overlap_end - interval['old_start']
                new_start = interval['new_start'] + offset_start
                new_end = interval['new_start'] + offset_end
            else:
                offset_start = interval['old_end'] - overlap_end
                offset_end = interval['old_end'] - overlap_start
                new_start = interval['new_start'] + offset_start
                new_end = interval['new_start'] + offset_end
            
            results.append((interval['new_segment'], new_start, new_end, interval['orientation']))
        
        return results


if __name__ == "__main__":
    print("Advanced Graph Mapper - Run via run_lift_advanced.py")





