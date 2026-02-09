#!/usr/bin/env python3
"""
GAF Lifter - Lift GAF alignments using graph chain
TRUE graph-to-graph remapping
"""

import sys


class LiftedAlignment:
    """Lifted GAF alignment"""
    
    def __init__(self, original, new_path='', new_path_length=0,
                 new_path_start=0, new_path_end=0,
                 lift_status='OK', unmapped_nodes=None):
        """
        Args:
            original: Original GAFAlignment
            new_path: New path string
            new_path_length: New path total length
            new_path_start: New path start coordinate
            new_path_end: New path end coordinate
            lift_status: 'OK', 'PARTIAL', or 'UNMAPPED'
            unmapped_nodes: List of unmapped node names
        """
        self.original = original
        self.new_path = new_path
        self.new_path_length = new_path_length
        self.new_path_start = new_path_start
        self.new_path_end = new_path_end
        self.lift_status = lift_status
        self.unmapped_nodes = unmapped_nodes or []
    
    def to_gaf_alignment(self):
        """Convert to GAFAlignment"""
        from src.io.gaf_handler import GAFAlignment
        
        lifted = GAFAlignment()
        lifted.query_name = self.original.query_name
        lifted.query_length = self.original.query_length
        lifted.query_start = self.original.query_start
        lifted.query_end = self.original.query_end
        lifted.strand = self.original.strand
        lifted.path = self.new_path if self.new_path else self.original.path
        lifted.path_length = self.new_path_length if self.new_path_length > 0 else self.original.path_length
        lifted.path_start = self.new_path_start
        lifted.path_end = self.new_path_end
        lifted.num_matches = self.original.num_matches
        lifted.block_length = self.original.block_length
        
        # Adjust MAPQ based on lift status
        if self.lift_status == 'OK':
            lifted.mapq = self.original.mapq
        elif self.lift_status == 'PARTIAL':
            lifted.mapq = max(0, self.original.mapq - 10)
        else:
            lifted.mapq = 0
        
        # Add lift status tag
        lifted.tags = self.original.tags.copy()
        lifted.tags['LS'] = self.lift_status
        
        return lifted
    
    def is_lifted(self):
        """Check if successfully lifted"""
        return self.lift_status in ('OK', 'PARTIAL')


class GAFLifter:
    """Lifts GAF alignments using graph chain"""
    
    def __init__(self, graph_chain):
        """
        Initialize lifter
        
        Args:
            graph_chain: GraphChain object
        """
        self.chain = graph_chain
        
        # Build lookup
        self.node_map = {}
        for mapping in graph_chain.mappings:
            self.node_map[mapping.old_node] = mapping
        
        # Statistics
        self.stats = {
            'total': 0,
            'lifted': 0,
            'partial': 0,
            'unmapped': 0,
            'nodes_translated': 0,
            'nodes_unmapped': 0
        }
    
    def lift_alignment(self, alignment):
        """
        Lift single GAF alignment
        
        Args:
            alignment: GAFAlignment object
            
        Returns:
            LiftedAlignment object
        """
        self.stats['total'] += 1
        
        # Get path nodes
        old_nodes = alignment.get_path_nodes()
        
        # Translate each node
        new_nodes = []
        unmapped = []
        total_new_length = 0
        
        for node_name, orient in old_nodes:
            # Find mapping
            mapping = self._find_mapping(node_name)
            
            if mapping:
                # Translate to new node
                new_orient = self._combine_orientations(orient, mapping.new_orient)
                new_nodes.append((mapping.new_node, new_orient))
                total_new_length += mapping.new_end - mapping.new_start
                self.stats['nodes_translated'] += 1
            else:
                unmapped.append(node_name)
                self.stats['nodes_unmapped'] += 1
        
        # Determine status
        if len(unmapped) == 0 and len(new_nodes) > 0:
            lift_status = 'OK'
            self.stats['lifted'] += 1
        elif len(new_nodes) > 0:
            lift_status = 'PARTIAL'
            self.stats['partial'] += 1
        else:
            lift_status = 'UNMAPPED'
            self.stats['unmapped'] += 1
        
        # Build new path
        new_path = self._build_path_string(new_nodes)
        
        # Adjust coordinates
        new_start, new_end = self._adjust_coordinates(
            alignment.path_start, alignment.path_end,
            old_nodes, new_nodes
        )
        
        return LiftedAlignment(
            original=alignment,
            new_path=new_path,
            new_path_length=total_new_length,
            new_path_start=new_start,
            new_path_end=new_end,
            lift_status=lift_status,
            unmapped_nodes=unmapped
        )
    
    def _find_mapping(self, node_name):
        """Find mapping for node (try exact, base name, etc.)"""
        # Exact match
        if node_name in self.node_map:
            return self.node_map[node_name]
        
        # Try base name (chr1:100-200 → chr1)
        if ':' in node_name:
            base = node_name.split(':')[0]
            if base in self.node_map:
                return self.node_map[base]
        
        return None
    
    def _combine_orientations(self, path_orient, mapping_orient):
        """Combine orientations"""
        if path_orient == mapping_orient:
            return '+'
        else:
            return '-'
    
    def _build_path_string(self, nodes):
        """Build GAF path string from nodes"""
        if not nodes:
            return ''
        
        parts = []
        for node, orient in nodes:
            prefix = '>' if orient == '+' else '<'
            parts.append(f"{prefix}{node}")
        
        return ''.join(parts)
    
    def _adjust_coordinates(self, old_start, old_end, old_nodes, new_nodes):
        """Adjust path coordinates based on node mappings"""
        if not new_nodes:
            return old_start, old_end
        
        # Calculate scaling factor
        old_total = 0
        new_total = 0
        
        for (old_name, _), (new_name, _) in zip(old_nodes, new_nodes):
            mapping = self._find_mapping(old_name)
            if mapping:
                old_total += mapping.old_end - mapping.old_start
                new_total += mapping.new_end - mapping.new_start
        
        if old_total == 0:
            return old_start, old_end
        
        # Scale coordinates
        scale = new_total / old_total
        new_start = int(old_start * scale)
        new_end = int(old_end * scale)
        
        return new_start, new_end
    
    def lift_gaf_file(self, input_gaf, output_gaf, unmapped_file=None, show_progress=True):
        """
        Lift entire GAF file
        
        Args:
            input_gaf: Input GAF file
            output_gaf: Output GAF file
            unmapped_file: Optional file for unmapped alignments
            show_progress: Show progress
            
        Returns:
            Statistics dictionary
        """
        from src.io.gaf_handler import GAFReader, GAFWriter
        
        print(f"\nLifting GAF file...")
        print(f"  Input: {input_gaf}")
        print(f"  Output: {output_gaf}")
        
        # Count total
        reader = GAFReader(input_gaf, skip_unmapped=False)
        total = sum(1 for _ in reader)
        print(f"  Total alignments: {total:,}")
        
        # Process alignments
        reader = GAFReader(input_gaf, skip_unmapped=False)
        unmapped_alignments = []
        
        processed = 0
        last_percent = -1
        
        with GAFWriter(output_gaf) as writer:
            writer.write_comment(f"Lifted from: {input_gaf}")
            writer.write_comment(f"Chain: {self.chain.chain_id}")
            
            for aln in reader:
                lifted = self.lift_alignment(aln)
                
                if lifted.is_lifted():
                    writer.write(lifted.to_gaf_alignment())
                else:
                    unmapped_alignments.append(aln)
                
                # Progress
                processed += 1
                if show_progress and total > 0:
                    percent = int(processed * 100 / total)
                    if percent != last_percent and percent % 20 == 0:
                        print(f"  {percent}% ({processed:,}/{total:,}) - "
                              f"Lifted: {self.stats['lifted']:,}")
                        last_percent = percent
        
        # Write unmapped
        if unmapped_file and unmapped_alignments:
            with GAFWriter(unmapped_file) as writer:
                writer.write_comment("Unmapped alignments")
                for aln in unmapped_alignments:
                    writer.write(aln)
        
        return self.get_statistics()
    
    def get_statistics(self):
        """Get lift statistics"""
        total = self.stats['total']
        return {
            'total_alignments': total,
            'lifted': self.stats['lifted'],
            'partial': self.stats['partial'],
            'unmapped': self.stats['unmapped'],
            'lift_rate': self.stats['lifted'] / total * 100 if total > 0 else 0,
            'nodes_translated': self.stats['nodes_translated'],
            'nodes_unmapped': self.stats['nodes_unmapped']
        }
    
    def print_statistics(self):
        """Print statistics"""
        stats = self.get_statistics()
        
        print(f"\n{'='*60}")
        print("GAF LIFTOVER STATISTICS")
        print(f"{'='*60}")
        print(f"Total alignments:    {stats['total_alignments']:,}")
        print(f"Successfully lifted: {stats['lifted']:,} ({stats['lift_rate']:.1f}%)")
        print(f"Partially lifted:    {stats['partial']:,}")
        print(f"Unmapped:            {stats['unmapped']:,}")
        print(f"\nNodes translated:    {stats['nodes_translated']:,}")
        print(f"Nodes unmapped:      {stats['nodes_unmapped']:,}")
        print(f"{'='*60}\n")


def lift_gaf(input_gaf, chain_file, output_gaf, unmapped_file=None):
    """
    Main function to lift GAF file
    
    Args:
        input_gaf: Input GAF file
        chain_file: Graph chain file
        output_gaf: Output GAF file
        unmapped_file: Optional unmapped output
        
    Returns:
        Statistics dictionary
    """
    from src.mapper.chain_builder import read_chain
    
    print(f"\n{'='*70}")
    print("GAF LIFTOVER")
    print(f"{'='*70}")
    print(f"Input GAF:   {input_gaf}")
    print(f"Chain file:  {chain_file}")
    print(f"Output GAF:  {output_gaf}")
    print()
    
    # Load chain
    print("Loading graph chain...")
    chain = read_chain(chain_file)
    
    # Create lifter
    lifter = GAFLifter(chain)
    stats = lifter.lift_gaf_file(input_gaf, output_gaf, unmapped_file)
    
    lifter.print_statistics()
    
    print(f"✅ Liftover complete: {output_gaf}")
    
    return stats


def main():
    """Command-line interface"""
    if len(sys.argv) < 2:
        print("GAF Lifter - Graph alignment liftover tool")
        print()
        print("Usage:")
        print("  python -m src.lifter.gaf_lifter lift <input.gaf> <chain> <output.gaf>")
        print("  python -m src.lifter.gaf_lifter lift <input.gaf> <chain> <output.gaf> --unmapped <unmapped.gaf>")
        print()
        print("Examples:")
        print("  # Create chain first:")
        print("  python -m src.chain.graph_chain create old.gfa new.gfa mapping.chain")
        print()
        print("  # Then lift GAF:")
        print("  python -m src.lifter.gaf_lifter lift alignments.gaf mapping.chain lifted.gaf")
        sys.exit(1)
    
    command = sys.argv[1]
    
    if command == 'lift' and len(sys.argv) >= 5:
        input_gaf = sys.argv[2]
        chain_file = sys.argv[3]
        output_gaf = sys.argv[4]
        
        unmapped_file = None
        if '--unmapped' in sys.argv:
            idx = sys.argv.index('--unmapped')
            if idx + 1 < len(sys.argv):
                unmapped_file = sys.argv[idx + 1]
        
        lift_gaf(input_gaf, chain_file, output_gaf, unmapped_file)
    
    else:
        print(f"Unknown command: {command}")
        sys.exit(1)


if __name__ == '__main__':
    main()

