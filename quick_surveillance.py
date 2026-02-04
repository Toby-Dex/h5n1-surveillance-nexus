#!/usr/bin/env python3
"""
H5N1 Quick Surveillance Script
Fast, simple script to download H5N1 data and generate reports
"""

import sys
import os

# Add project root to path
project_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, project_root)

import json
import pandas as pd
from datetime import datetime, timedelta
from Bio import Entrez, SeqIO
import requests
from config import Config

def quick_h5n1_download(max_sequences=50):
    """Download H5N1 data quickly"""
    print("🔍 Downloading H5N1 surveillance data...")
    
    # Set up NCBI
    Entrez.email = Config.NCBI_EMAIL
    
    # Search for recent H5N1 sequences
    search_term = f'("Influenza A virus"[Organism] AND H5N1[All Fields] AND "2024/01/01"[Publication Date]:"2026/01/26"[Publication Date])'
    
    handle = Entrez.esearch(
        db="nucleotide",
        term=search_term,
        retmax=max_sequences,
        sort="pub+date"
    )
    
    search_results = Entrez.read(handle)
    handle.close()
    
    print(f"📊 Found {len(search_results['IdList'])} sequences")
    
    # Download first batch
    if search_results['IdList']:
        print("⬇️ Downloading sequence metadata...")
        
        handle = Entrez.efetch(
            db="nucleotide",
            id=search_results['IdList'][:20],  # Just first 20 for speed
            rettype="gb",
            retmode="text"
        )
        
        sequences = list(SeqIO.parse(handle, "genbank"))
        handle.close()
        
        print(f"✅ Downloaded {len(sequences)} sequences")
        return sequences
    
    return []

def extract_quick_metadata(sequences):
    """Extract metadata quickly"""
    print("📋 Extracting metadata...")
    
    data = []
    for seq in sequences:
        metadata = {
            'accession': seq.id.split('.')[0],
            'description': seq.description[:100],
            'length': len(seq.seq),
            'date': 'Unknown',
            'country': 'Unknown',
            'host': 'Unknown',
            'segment': 'Unknown'
        }
        
        # Extract basic info from features
        for feature in seq.features:
            if feature.type == "source":
                qualifiers = feature.qualifiers
                if "collection_date" in qualifiers:
                    metadata['date'] = qualifiers["collection_date"][0]
                if "country" in qualifiers:
                    metadata['country'] = qualifiers["country"][0].split(':')[0]
                if "host" in qualifiers:
                    metadata['host'] = qualifiers["host"][0]
        
        # Guess segment from description
        desc_lower = seq.description.lower()
        if any(term in desc_lower for term in ["segment 4", "ha", "hemagglutinin"]):
            metadata['segment'] = "HA"
        elif any(term in desc_lower for term in ["segment 6", "na", "neuraminidase"]):
            metadata['segment'] = "NA"
        elif any(term in desc_lower for term in ["segment 1", "pb2"]):
            metadata['segment'] = "PB2"
        elif any(term in desc_lower for term in ["segment 8", "ns"]):
            metadata['segment'] = "NS"
        
        data.append(metadata)
    
    return pd.DataFrame(data)

def generate_quick_report(df):
    """Generate a quick surveillance report"""
    print("📊 Generating surveillance report...")
    
    report = {
        'timestamp': datetime.now().isoformat(),
        'summary': {
            'total_sequences': len(df),
            'unique_countries': df['country'].nunique() if 'country' in df.columns else 0,
            'unique_hosts': df['host'].nunique() if 'host' in df.columns else 0,
            'date_range': {
                'earliest': df['date'].min() if 'date' in df.columns else 'Unknown',
                'latest': df['date'].max() if 'date' in df.columns else 'Unknown'
            }
        },
        'geographic_distribution': df['country'].value_counts().to_dict() if 'country' in df.columns else {},
        'host_distribution': df['host'].value_counts().to_dict() if 'host' in df.columns else {},
        'segment_distribution': df['segment'].value_counts().to_dict() if 'segment' in df.columns else {},
        'alerts': []
    }
    
    # Generate simple alerts based on data
    if report['summary']['total_sequences'] > 30:
        report['alerts'].append({
            'level': 'HIGH',
            'message': f"High volume of H5N1 sequences detected ({report['summary']['total_sequences']} sequences)"
        })
    
    if 'United States' in report['geographic_distribution'] and report['geographic_distribution']['United States'] > 5:
        report['alerts'].append({
            'level': 'MEDIUM',
            'message': f"Increased H5N1 activity in United States ({report['geographic_distribution']['United States']} detections)"
        })
    
    return report

def save_reports(df, report):
    """Save data and reports"""
    print("💾 Saving reports...")
    
    # Create outputs directory
    os.makedirs('data/outputs', exist_ok=True)
    
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    
    # Save CSV data
    csv_path = f'data/outputs/h5n1_data_{timestamp}.csv'
    df.to_csv(csv_path, index=False)
    print(f"📄 Saved data: {csv_path}")
    
    # Save JSON report
    json_path = f'data/outputs/h5n1_report_{timestamp}.json'
    with open(json_path, 'w') as f:
        json.dump(report, f, indent=2)
    print(f"📄 Saved report: {json_path}")
    
    # Save HTML summary
    html_path = f'data/outputs/h5n1_summary_{timestamp}.html'
    create_html_summary(report, html_path)
    print(f"📄 Saved summary: {html_path}")
    
    return csv_path, json_path, html_path

def create_html_summary(report, output_path):
    """Create a simple HTML summary"""
    html_content = f"""
    <!DOCTYPE html>
    <html>
    <head>
        <title>H5N1 Surveillance Report</title>
        <style>
            body {{ font-family: Arial, sans-serif; margin: 40px; background: #f5f5f5; }}
            .container {{ background: white; padding: 30px; border-radius: 8px; box-shadow: 0 2px 10px rgba(0,0,0,0.1); }}
            h1 {{ color: #d32f2f; }}
            .metric {{ background: #e3f2fd; padding: 15px; margin: 10px 0; border-radius: 5px; }}
            .alert {{ background: #ffebee; border-left: 4px solid #f44336; padding: 15px; margin: 10px 0; }}
            .success {{ background: #e8f5e8; border-left: 4px solid #4caf50; padding: 15px; margin: 10px 0; }}
        </style>
    </head>
    <body>
        <div class="container">
            <h1>🦠 H5N1 Surveillance Report</h1>
            <p><strong>Generated:</strong> {report['timestamp']}</p>
            
            <h2>📊 Summary Statistics</h2>
            <div class="metric">
                <strong>Total Sequences:</strong> {report['summary']['total_sequences']}<br>
                <strong>Countries Affected:</strong> {report['summary']['unique_countries']}<br>
                <strong>Host Species:</strong> {report['summary']['unique_hosts']}
            </div>
            
            <h2>🌍 Geographic Distribution</h2>
            <div class="metric">
                {' | '.join([f"{country}: {count}" for country, count in list(report['geographic_distribution'].items())[:5]])}
            </div>
            
            <h2>⚠️ Alerts</h2>
            {' '.join([f'<div class="alert"><strong>{alert["level"]}:</strong> {alert["message"]}</div>' for alert in report['alerts']])}
            
            {f'<div class="success">✅ System operating normally - no critical alerts</div>' if not report['alerts'] else ''}
        </div>
    </body>
    </html>
    """
    
    with open(output_path, 'w') as f:
        f.write(html_content)

def main():
    """Main function - fast H5N1 surveillance"""
    print("🦠 H5N1 Quick Surveillance System")
    print("=" * 50)
    
    try:
        # Validate config
        if not Config.validate():
            print("❌ Please update your email in config.py first!")
            return
        
        # Quick download
        sequences = quick_h5n1_download(max_sequences=30)
        
        if not sequences:
            print("⚠️ No sequences downloaded. Using demo data...")
            # Create minimal demo data
            demo_data = {
                'accession': ['MZ123456', 'MZ123457', 'MZ123458'],
                'description': ['H5N1 sample 1', 'H5N1 sample 2', 'H5N1 sample 3'],
                'length': [1600, 1500, 1700],
                'date': ['2024-12-01', '2024-12-02', '2024-12-03'],
                'country': ['United States', 'Canada', 'Netherlands'],
                'host': ['wild goose', 'duck', 'chicken'],
                'segment': ['HA', 'NA', 'PB2']
            }
            df = pd.DataFrame(demo_data)
        else:
            # Extract metadata
            df = extract_quick_metadata(sequences)
        
        # Generate report
        report = generate_quick_report(df)
        
        # Save everything
        csv_path, json_path, html_path = save_reports(df, report)
        
        # Print summary
        print("\n🎉 SUCCESS!")
        print(f"📊 Analyzed: {report['summary']['total_sequences']} sequences")
        print(f"🌍 Countries: {report['summary']['unique_countries']}")
        print(f"⚠️ Alerts: {len(report['alerts'])}")
        print(f"\n📁 Files created:")
        print(f"   - {csv_path}")
        print(f"   - {json_path}")
        print(f"   - {html_path}")
        print(f"\n🌐 Open {html_path} in your browser to view the report!")
        
        # Show alerts
        if report['alerts']:
            print(f"\n⚠️ ALERTS:")
            for alert in report['alerts']:
                print(f"   {alert['level']}: {alert['message']}")
        
    except Exception as e:
        print(f"❌ Error: {e}")
        print("Check your internet connection and NCBI email configuration")

if __name__ == "__main__":
    main()
