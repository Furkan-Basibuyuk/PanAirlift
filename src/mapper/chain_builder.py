#!/usr/bin/env python3
"""
Graph Chain - Graph-to-graph coordinate mapping
Creates and manages chain files for graph remapping
"""

import sys
import os


class GraphChain:
    """Chain structure for graph-to-graph mapping"""
    
    def __init__(self, chain_id=1):
        self.chain_id = chain_id
        self.mappings = []      # List of NodeMapping objects
        self.unmappable = set() # Set of unmappable node names
        self.score = 0
    
    def add_mapping(self, mapping):
        """Add node mapping"""
        self.mappings.append(mapping)
    
    def add_unmappable(self, node_name):
        """Mark node as unmappable"""
        self.unmappable.add(node_name)
    
    def get_mapping(self, old_node):
        """Get mapping for old node"""
        for m in self.mappings:
            if m.old_node == old_node:
                return m
        return None
    
    def is_mappable(self, old_node):
        """Check if node is mappable"""
        return old_node not in self.unmappable and self.get_mapping(old_node) is not None
    
    def __repr__(self):
        return f"GraphChain(id={self.chain_id}, {len(self.mappings)} mappings, {len(self.unmappable)} unmappable)"


def write_chain(chain, filepath):
    """
    Write graph chain to file
    
    Format:
        ##graph-chain version 1.0
        ##chain <id> <num_mappings> <num_unmappable>
        M <old> <new> <old_orient> <new_orient> <old_start> <old_end> <new_start> <new_end> <identity>
        U <node>
    """
    with open(filepath, 'w') as f:
        # Header
        f.write("##graph-chain version 1.0\n")
        f.write(f"##chain {chain.chain_id} {len(chain.mappings)} {len(chain.unmappable)}\n")
        
        # Mappings
        for m in chain.mappings:
            f.write(f"M\t{m.old_node}\t{m.new_node}\t{m.old_orient}\t{m.new_orient}\t"
                   f"{m.old_start}\t{m.old_end}\t{m.new_start}\t{m.new_end}\t{m.identity:.4f}\n")
        
        # Unmappable nodes
        for node in sorted(chain.unmappable):
            f.write(f"U\t{node}\n")
    
    print(f"✅ Chain written: {filepath}")


def read_chain(filepath):
    """Read graph chain from file"""
    from src.mapper.node_mapper import NodeMapping
    
    chain = GraphChain(chain_id=1)
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                if line.startswith('##chain'):
                    parts = line.split()
                    if len(parts) >= 2:
                        chain.chain_id = int(parts[1])
                continue
            
            fields = line.split('\t')
            record_type = fields[0]
            
            if record_type == 'M' and len(fields) >= 10:
                mapping = NodeMapping(
                    old_node=fields[1],
                    new_node=fields[2],
                    old_orient=fields[3],
                    new_orient=fields[4],
                    old_start=int(fields[5]),
                    old_end=int(fields[6]),
                    new_start=int(fields[7]),
                    new_end=int(fields[8]),
                    identity=float(fields[9]),
                    is_exact=(float(fields[9]) == 1.0)
                )
                chain.add_mapping(mapping)
            
            elif record_type == 'U' and len(fields) >= 2:
                chain.add_unmappable(fields[1])
    
    print(f"✅ Chain loaded: {len(chain.mappings)} mappings, {len(chain.unmappable)} unmappable")
    return chain


def create_chain_from_gfa(old_gfa_path, new_gfa_path, output_chain_path, min_identity=0.9):
    """
    Create graph chain from two GFA files
    
    Args:
        old_gfa_path: Source GFA file
        new_gfa_path: Target GFA file
        output_chain_path: Output chain file
        min_identity: Minimum sequence identity
        
    Returns:
        GraphChain object
    """
    from src.io.gfa_parser import parse_gfa_file
    from src.mapper.node_mapper import GraphMapper
    
    print(f"\n{'='*70}")
    print("CREATING GRAPH CHAIN")
    print(f"{'='*70}")
    print(f"Source GFA: {old_gfa_path}")
    print(f"Target GFA: {new_gfa_path}")
    print(f"Output: {output_chain_path}")
    print()
    
    # Parse GFA files
    print("Parsing source GFA...")
    old_graph = parse_gfa_file(old_gfa_path, show_progress=True)
    
    print("\nParsing target GFA...")
    new_graph = parse_gfa_file(new_gfa_path, show_progress=True)
    
    print(f"\nSource graph: {old_graph}")
    print(f"Target graph: {new_graph}")
    
    # Create mapper
    mapper = GraphMapper(old_graph, new_graph)
    
    # Generate mappings
    mappings, unmappable = mapper.create_mappings(min_identity)
    
    # Create chain
    chain = GraphChain(chain_id=1)
    for mapping in mappings.values():
        chain.add_mapping(mapping)
    for node in unmappable:
        chain.add_unmappable(node)
    
    # Write chain
    write_chain(chain, output_chain_path)
    
    print(f"\n{'='*70}")
    print("✅ GRAPH CHAIN CREATED")
    print(f"{'='*70}\n")
    
    return chain


def main():
    """Command-line interface"""
    if len(sys.argv) < 2:
        print("Graph Chain - Graph-to-graph mapping tool")
        print()
        print("Usage:")
        print("  python -m src.chain.graph_chain create <old.gfa> <new.gfa> <output.chain>")
        print("  python -m src.chain.graph_chain info <chain_file>")
        print()
        print("Options:")
        print("  --min-identity FLOAT  Minimum identity (default: 0.9)")
        sys.exit(1)
    
    command = sys.argv[1]
    
    if command == 'create' and len(sys.argv) >= 5:
        old_gfa = sys.argv[2]
        new_gfa = sys.argv[3]
        output_chain = sys.argv[4]
        
        min_identity = 0.9
        if '--min-identity' in sys.argv:
            idx = sys.argv.index('--min-identity')
            min_identity = float(sys.argv[idx + 1])
        
        create_chain_from_gfa(old_gfa, new_gfa, output_chain, min_identity)
    
    elif command == 'info' and len(sys.argv) >= 3:
        chain = read_chain(sys.argv[2])
        
        print(f"\n{'='*60}")
        print("GRAPH CHAIN INFO")
        print(f"{'='*60}")
        print(f"Chain ID: {chain.chain_id}")
        print(f"Mappings: {len(chain.mappings)}")
        print(f"Unmappable: {len(chain.unmappable)}")
        
        # Stats
        exact = sum(1 for m in chain.mappings if m.is_exact)
        avg_id = sum(m.identity for m in chain.mappings) / len(chain.mappings) if chain.mappings else 0
        orient_changes = sum(1 for m in chain.mappings if m.old_orient != m.new_orient)
        
        print(f"Exact matches: {exact}")
        print(f"Avg identity: {avg_id:.2%}")
        print(f"Orientation changes: {orient_changes}")
        print(f"{'='*60}\n")
    
    else:
        print(f"Unknown command: {command}")
        sys.exit(1)


if __name__ == '__main__':
    main()

