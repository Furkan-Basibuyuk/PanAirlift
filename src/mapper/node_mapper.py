#!/usr/bin/env python3
"""
Graph Mapper - Node-to-node mapping between graphs
Uses multiple strategies to find corresponding nodes
"""

import hashlib
from collections import defaultdict


class NodeMapping:
    """Mapping between two nodes"""
    
    __slots__ = ('old_node', 'new_node', 'old_orient', 'new_orient',
                 'old_start', 'old_end', 'new_start', 'new_end',
                 'identity', 'is_exact')
    
    def __init__(self, old_node, new_node, 
                 old_orient='+', new_orient='+',
                 old_start=0, old_end=0,
                 new_start=0, new_end=0,
                 identity=1.0, is_exact=True):
        self.old_node = old_node
        self.new_node = new_node
        self.old_orient = old_orient
        self.new_orient = new_orient
        self.old_start = old_start
        self.old_end = old_end
        self.new_start = new_start
        self.new_end = new_end
        self.identity = identity
        self.is_exact = is_exact
    
    def __repr__(self):
        orient = f"{self.old_orient}/{self.new_orient}"
        return f"NodeMapping({self.old_node}→{self.new_node} [{orient}], id={self.identity:.2f})"


class GraphMapper:
    """Maps nodes between two graphs"""
    
    def __init__(self, old_graph, new_graph):
        """
        Initialize mapper
        
        Args:
            old_graph: Source GFAGraph
            new_graph: Target GFAGraph
        """
        self.old_graph = old_graph
        self.new_graph = new_graph
        
        # Build indices
        self.old_seq_hash = defaultdict(list)
        self.new_seq_hash = defaultdict(list)
        self.old_coord_index = {}
        self.new_coord_index = {}
        
        self._build_indices()
    
    def _build_indices(self):
        """Build lookup indices"""
        print("Building indices...")
        
        # Index old graph by sequence hash
        for name, seg in self.old_graph.segments.items():
            if seg.sequence:
                seq_hash = self._hash_seq(seg.sequence)
                self.old_seq_hash[seq_hash].append(name)
            
            # Index by linear coords
            if seg.has_linear_coords():
                for pos in range(seg.linear_start, seg.linear_end, 100):
                    self.old_coord_index[(seg.linear_chrom, pos)] = name
        
        # Index new graph
        for name, seg in self.new_graph.segments.items():
            if seg.sequence:
                seq_hash = self._hash_seq(seg.sequence)
                self.new_seq_hash[seq_hash].append(name)
            
            if seg.has_linear_coords():
                for pos in range(seg.linear_start, seg.linear_end, 100):
                    self.new_coord_index[(seg.linear_chrom, pos)] = name
        
        print(f"  Old graph: {len(self.old_graph.segments)} segments, "
              f"{len(self.old_seq_hash)} unique sequences")
        print(f"  New graph: {len(self.new_graph.segments)} segments, "
              f"{len(self.new_seq_hash)} unique sequences")
    
    def _hash_seq(self, seq):
        """Hash sequence for fast comparison"""
        return hashlib.md5(seq.upper().encode()).hexdigest()
    
    def find_exact_matches(self, show_progress=True):
        """
        Find nodes with exact sequence matches
        
        Returns:
            Dict[old_node_name, NodeMapping]
        """
        print("\nFinding exact sequence matches...")
        
        mappings = {}
        matched_new = set()
        
        total = len(self.old_graph.segments)
        processed = 0
        last_percent = -1
        
        for old_name, old_seg in self.old_graph.segments.items():
            processed += 1
            
            # Progress
            if show_progress and total > 0:
                percent = int(processed * 100 / total)
                if percent != last_percent and percent % 20 == 0:
                    print(f"  {percent}% ({processed:,}/{total:,}) - Found: {len(mappings):,}")
                    last_percent = percent
            
            if not old_seg.sequence:
                continue
            
            old_hash = self._hash_seq(old_seg.sequence)
            
            # Look for exact match
            if old_hash in self.new_seq_hash:
                for new_name in self.new_seq_hash[old_hash]:
                    if new_name in matched_new:
                        continue
                    
                    new_seg = self.new_graph.segments[new_name]
                    
                    # Verify exact match
                    if old_seg.sequence.upper() == new_seg.sequence.upper():
                        mappings[old_name] = NodeMapping(
                            old_node=old_name,
                            new_node=new_name,
                            old_orient='+',
                            new_orient='+',
                            old_start=0,
                            old_end=old_seg.length,
                            new_start=0,
                            new_end=new_seg.length,
                            identity=1.0,
                            is_exact=True
                        )
                        matched_new.add(new_name)
                        break
                    
                    # Check reverse complement
                    from src.io.gfa_parser import reverse_complement
                    if old_seg.sequence.upper() == reverse_complement(new_seg.sequence).upper():
                        mappings[old_name] = NodeMapping(
                            old_node=old_name,
                            new_node=new_name,
                            old_orient='+',
                            new_orient='-',
                            old_start=0,
                            old_end=old_seg.length,
                            new_start=0,
                            new_end=new_seg.length,
                            identity=1.0,
                            is_exact=True
                        )
                        matched_new.add(new_name)
                        break
        
        print(f"  ✓ Found {len(mappings):,} exact matches")
        return mappings
    
    def find_coordinate_matches(self, show_progress=True):
        """
        Find nodes by overlapping linear coordinates (rGFA)
        
        Returns:
            Dict[old_node_name, NodeMapping]
        """
        print("\nFinding coordinate-based matches...")
        
        mappings = {}
        matched_new = set()
        
        for old_name, old_seg in self.old_graph.segments.items():
            if not old_seg.has_linear_coords():
                continue
            
            # Find overlapping new node
            chrom = old_seg.linear_chrom
            mid_pos = (old_seg.linear_start + old_seg.linear_end) // 2
            
            # Search nearby coordinates
            new_node = None
            for offset in range(0, 1000, 100):
                for delta in [0, offset, -offset]:
                    key = (chrom, mid_pos + delta)
                    if key in self.new_coord_index:
                        candidate = self.new_coord_index[key]
                        if candidate not in matched_new:
                            new_node = candidate
                            break
                if new_node:
                    break
            
            if new_node:
                new_seg = self.new_graph.segments[new_node]
                
                # Calculate overlap
                overlap_start = max(old_seg.linear_start, new_seg.linear_start)
                overlap_end = min(old_seg.linear_end, new_seg.linear_end)
                overlap_len = max(0, overlap_end - overlap_start)
                
                if overlap_len > 0:
                    identity = overlap_len / old_seg.length
                    
                    mappings[old_name] = NodeMapping(
                        old_node=old_name,
                        new_node=new_node,
                        old_orient='+',
                        new_orient='+',
                        old_start=overlap_start - old_seg.linear_start,
                        old_end=overlap_end - old_seg.linear_start,
                        new_start=overlap_start - new_seg.linear_start,
                        new_end=overlap_end - new_seg.linear_start,
                        identity=identity,
                        is_exact=(identity == 1.0)
                    )
                    matched_new.add(new_node)
        
        print(f"  ✓ Found {len(mappings):,} coordinate matches")
        return mappings
    
    def find_name_matches(self, show_progress=True):
        """
        Find nodes with matching names
        
        Returns:
            Dict[old_node_name, NodeMapping]
        """
        print("\nFinding name-based matches...")
        
        mappings = {}
        
        for old_name, old_seg in self.old_graph.segments.items():
            if old_name in self.new_graph.segments:
                new_seg = self.new_graph.segments[old_name]
                
                # Check orientation
                identity = 1.0
                is_exact = True
                orient = '+'
                
                if old_seg.sequence and new_seg.sequence:
                    if old_seg.sequence.upper() == new_seg.sequence.upper():
                        identity = 1.0
                    else:
                        from src.io.gfa_parser import reverse_complement
                        if old_seg.sequence.upper() == reverse_complement(new_seg.sequence).upper():
                            orient = '-'
                            identity = 1.0
                        else:
                            # Calculate identity
                            min_len = min(len(old_seg.sequence), len(new_seg.sequence))
                            matches = sum(a == b for a, b in 
                                        zip(old_seg.sequence.upper()[:min_len],
                                            new_seg.sequence.upper()[:min_len]))
                            identity = matches / min_len if min_len > 0 else 0
                            is_exact = False
                
                mappings[old_name] = NodeMapping(
                    old_node=old_name,
                    new_node=old_name,
                    old_orient='+',
                    new_orient=orient,
                    old_start=0,
                    old_end=old_seg.length,
                    new_start=0,
                    new_end=new_seg.length,
                    identity=identity,
                    is_exact=is_exact
                )
        
        print(f"  ✓ Found {len(mappings):,} name matches")
        return mappings
    
    def create_mappings(self, min_identity=0.9):
        """
        Create complete node mappings using all strategies
        
        Args:
            min_identity: Minimum sequence identity threshold
            
        Returns:
            Dict[old_node_name, NodeMapping]
        """
        print(f"\nCreating node mappings (min_identity={min_identity})...")
        
        all_mappings = {}
        
        # Strategy 1: Exact sequence matches (highest priority)
        exact = self.find_exact_matches()
        all_mappings.update(exact)
        
        # Strategy 2: Coordinate matches
        coords = self.find_coordinate_matches()
        for name, mapping in coords.items():
            if name not in all_mappings:
                all_mappings[name] = mapping
        
        # Strategy 3: Name matches
        names = self.find_name_matches()
        for name, mapping in names.items():
            if name not in all_mappings:
                all_mappings[name] = mapping
        
        # Filter by identity
        filtered = {}
        for name, mapping in all_mappings.items():
            if mapping.identity >= min_identity:
                filtered[name] = mapping
        
        # Find unmappable nodes
        unmappable = set(self.old_graph.segments.keys()) - set(filtered.keys())
        
        print(f"\nMapping summary:")
        print(f"  Total old nodes: {len(self.old_graph.segments)}")
        print(f"  Mapped nodes: {len(filtered)}")
        print(f"  Unmappable nodes: {len(unmappable)}")
        print(f"  Mapping rate: {len(filtered)/len(self.old_graph.segments)*100:.1f}%")
        
        return filtered, unmappable


if __name__ == "__main__":
    print("Graph Mapper - Run via graph_chain.py")

