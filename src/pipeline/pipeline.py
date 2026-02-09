#!/usr/bin/env python3
"""
AirLift Pipeline - Main orchestrator for graph-to-graph remapping
Simple, clean, and modular pipeline
"""

import sys
import os


def run_complete_pipeline(source_gfa, target_gfa, input_gaf, output_dir,
                          chain_file=None, min_identity=0.9, save_unmapped=True):
    """
    Run complete graph-to-graph remapping pipeline
    
    Args:
        source_gfa: Source (old) GFA graph file
        target_gfa: Target (new) GFA graph file
        input_gaf: Input GAF alignment file
        output_dir: Output directory
        chain_file: Pre-existing chain file (optional, will create if None)
        min_identity: Minimum sequence identity for node mapping
        save_unmapped: Save unmapped alignments to separate file
        
    Returns:
        Dictionary with output file paths and statistics
    """
    from src.mapper.chain_builder import create_chain_from_gfa, read_chain
    from src.lifter.gaf_lifter import lift_gaf
    
    print(f"\n{'='*80}")
    print("AIRLIFT GRAPH-TO-GRAPH REMAPPING PIPELINE")
    print(f"{'='*80}")
    print(f"Source GFA:    {source_gfa}")
    print(f"Target GFA:    {target_gfa}")
    print(f"Input GAF:     {input_gaf}")
    print(f"Output dir:    {output_dir}")
    print(f"Min identity:  {min_identity}")
    print(f"{'='*80}\n")
    
    # Validate inputs
    for path, name in [(source_gfa, 'Source GFA'), (target_gfa, 'Target GFA'), (input_gaf, 'Input GAF')]:
        if not os.path.exists(path):
            raise FileNotFoundError(f"{name} not found: {path}")
    
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    
    # Step 1: Create or load graph chain
    if chain_file and os.path.exists(chain_file):
        print(f"Using existing chain file: {chain_file}")
        chain = read_chain(chain_file)
    else:
        chain_file = os.path.join(output_dir, 'graph.chain')
        print("Creating graph chain...")
        chain = create_chain_from_gfa(source_gfa, target_gfa, chain_file, min_identity)
    
    # Step 2: Lift GAF alignments
    output_gaf = os.path.join(output_dir, 'lifted.gaf')
    unmapped_gaf = os.path.join(output_dir, 'unmapped.gaf') if save_unmapped else None
    
    print("\nLifting GAF alignments...")
    stats = lift_gaf(input_gaf, chain_file, output_gaf, unmapped_gaf)
    
    # Summary
    print(f"\n{'='*80}")
    print("✅ PIPELINE COMPLETE")
    print(f"{'='*80}")
    print(f"Output files:")
    print(f"  Chain file:      {chain_file}")
    print(f"  Lifted GAF:      {output_gaf}")
    if save_unmapped:
        print(f"  Unmapped GAF:    {unmapped_gaf}")
    print(f"\nStatistics:")
    print(f"  Total alignments:    {stats['total_alignments']:,}")
    print(f"  Successfully lifted: {stats['lifted']:,} ({stats['lift_rate']:.1f}%)")
    print(f"  Partially lifted:    {stats['partial']:,}")
    print(f"  Unmapped:            {stats['unmapped']:,}")
    print(f"{'='*80}\n")
    
    return {
        'chain_file': chain_file,
        'output_gaf': output_gaf,
        'unmapped_gaf': unmapped_gaf,
        'statistics': stats
    }


def quick_remap(source_gfa, target_gfa, input_gaf, output_gaf):
    """
    Quick remap - single command interface
    
    Args:
        source_gfa: Source GFA file
        target_gfa: Target GFA file
        input_gaf: Input GAF file
        output_gaf: Output GAF file
        
    Returns:
        Statistics dictionary
    """
    import tempfile
    
    # Create temp directory for intermediate files
    output_dir = tempfile.mkdtemp(prefix='airlift_')
    
    print(f"Quick remap mode - using temp directory: {output_dir}")
    
    result = run_complete_pipeline(
        source_gfa=source_gfa,
        target_gfa=target_gfa,
        input_gaf=input_gaf,
        output_dir=output_dir,
        save_unmapped=False
    )
    
    # Move output to desired location
    import shutil
    shutil.move(result['output_gaf'], output_gaf)
    
    print(f"\n✅ Quick remap complete: {output_gaf}")
    
    return result['statistics']


def main():
    """Command-line interface"""
    if len(sys.argv) < 2:
        print("AirLift Pipeline - Graph-to-graph remapping")
        print()
        print("Usage:")
        print("  # Full pipeline with control:")
        print("  python -m src.pipeline.run_pipeline full <source.gfa> <target.gfa> <input.gaf> <output_dir>")
        print()
        print("  # Quick remap (single command):")
        print("  python -m src.pipeline.run_pipeline quick <source.gfa> <target.gfa> <input.gaf> <output.gaf>")
        print()
        print("Options:")
        print("  --chain FILE         Use existing chain file")
        print("  --min-identity NUM   Minimum identity (default: 0.9)")
        print("  --no-unmapped        Don't save unmapped alignments")
        print()
        print("Examples:")
        print("  # Full pipeline:")
        print("  python -m src.pipeline.run_pipeline full old.gfa new.gfa alignments.gaf results/")
        print()
        print("  # Quick remap:")
        print("  python -m src.pipeline.run_pipeline quick old.gfa new.gfa in.gaf out.gaf")
        sys.exit(1)
    
    command = sys.argv[1]
    
    if command == 'full' and len(sys.argv) >= 6:
        source_gfa = sys.argv[2]
        target_gfa = sys.argv[3]
        input_gaf = sys.argv[4]
        output_dir = sys.argv[5]
        
        # Parse options
        chain_file = None
        if '--chain' in sys.argv:
            idx = sys.argv.index('--chain')
            chain_file = sys.argv[idx + 1]
        
        min_identity = 0.9
        if '--min-identity' in sys.argv:
            idx = sys.argv.index('--min-identity')
            min_identity = float(sys.argv[idx + 1])
        
        save_unmapped = '--no-unmapped' not in sys.argv
        
        run_complete_pipeline(
            source_gfa=source_gfa,
            target_gfa=target_gfa,
            input_gaf=input_gaf,
            output_dir=output_dir,
            chain_file=chain_file,
            min_identity=min_identity,
            save_unmapped=save_unmapped
        )
    
    elif command == 'quick' and len(sys.argv) >= 6:
        source_gfa = sys.argv[2]
        target_gfa = sys.argv[3]
        input_gaf = sys.argv[4]
        output_gaf = sys.argv[5]
        
        quick_remap(source_gfa, target_gfa, input_gaf, output_gaf)
    
    else:
        print(f"Unknown command or missing arguments: {command}")
        sys.exit(1)


if __name__ == '__main__':
    main()

