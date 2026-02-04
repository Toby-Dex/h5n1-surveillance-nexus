"""
H5N1 NCBI Data Downloader
Downloads H5N1 influenza sequences from NCBI databases
"""

import sys
import os

# Add the project root directory to Python path
project_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, project_root)

from Bio import Entrez, SeqIO
import pandas as pd
import time
import sqlite3
from datetime import datetime
import logging

# Try to import config from the project root
try:
    from config import Config
except ImportError:
    # Fallback: try to load config from the parent directories
    config_path = os.path.join(project_root, 'config.py')
    if os.path.exists(config_path):
        import importlib.util
        spec = importlib.util.spec_from_file_location("config", config_path)
        config_module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(config_module)
        Config = config_module.Config
    else:
        raise ImportError("Cannot find config.py file. Please ensure config.py is in the project root directory.")

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class H5N1DataDownloader:
    """
    Downloads H5N1 sequences from NCBI GenBank database
    """
    
    def __init__(self, email=None, api_key=None):
        """
        Initialize the downloader
        
        Args:
            email (str): Your email address (required by NCBI)
            api_key (str, optional): NCBI API key for higher rate limits
        """
        # Use config values if not provided
        email = email or Config.NCBI_EMAIL
        api_key = api_key or Config.NCBI_API_KEY
        
        if not email or email == "your_email@example.com":
            raise ValueError("Please provide a real email address in config.py for NCBI API access")
            
        Entrez.email = email
        if api_key:
            Entrez.api_key = api_key
            
        self.email = email
        logger.info(f"Initialized H5N1 downloader with email: {email}")
    
    def search_h5n1_sequences(self, start_date=None, end_date=None, max_results=None):
        """
        Search for H5N1 sequences in NCBI
        
        Args:
            start_date (str): Start date in YYYY/MM/DD format
            end_date (str): End date in YYYY/MM/DD format (default: today)
            max_results (int): Maximum number of results to return
            
        Returns:
            dict: Search results from NCBI
        """
        start_date = start_date or Config.START_DATE
        end_date = end_date or Config.END_DATE
        max_results = max_results or Config.MAX_SEQUENCES_PER_SEARCH
            
        # Construct search term for H5N1 sequences
        search_term = Config.get_search_term()
        
        logger.info(f"Searching NCBI with term: {search_term}")
        logger.info(f"Date range: {start_date} to {end_date}")
        logger.info(f"Max results: {max_results}")
        
        try:
            handle = Entrez.esearch(
                db="nucleotide",
                term=search_term,
                retmax=max_results,
                sort="pub+date"
            )
            
            search_results = Entrez.read(handle)
            handle.close()
            
            logger.info(f"Found {len(search_results['IdList'])} sequences")
            return search_results
            
        except Exception as e:
            logger.error(f"Error searching NCBI: {e}")
            raise
    
    def download_sequence_batch(self, id_list, batch_size=None):
        """
        Download sequences in batches to avoid overwhelming NCBI servers
        
        Args:
            id_list (list): List of NCBI sequence IDs
            batch_size (int): Number of sequences to download per batch
            
        Returns:
            list: List of SeqRecord objects
        """
        batch_size = batch_size or Config.BATCH_SIZE
        sequences = []
        total_batches = len(id_list) // batch_size + (1 if len(id_list) % batch_size else 0)
        
        logger.info(f"Downloading {len(id_list)} sequences in {total_batches} batches of {batch_size}")
        
        for i in range(0, len(id_list), batch_size):
            batch_num = i // batch_size + 1
            batch = id_list[i:i + batch_size]
            
            logger.info(f"Processing batch {batch_num}/{total_batches} ({len(batch)} sequences)")
            
            try:
                handle = Entrez.efetch(
                    db="nucleotide",
                    id=batch,
                    rettype="gb",
                    retmode="text"
                )
                
                batch_sequences = list(SeqIO.parse(handle, "genbank"))
                sequences.extend(batch_sequences)
                handle.close()
                
                # Be nice to NCBI servers
                time.sleep(Config.DOWNLOAD_DELAY)
                
                # Progress update
                total_downloaded = len(sequences)
                logger.info(f"Downloaded {total_downloaded}/{len(id_list)} sequences so far...")
                
            except Exception as e:
                logger.error(f"Error downloading batch {batch_num}: {e}")
                continue
        
        logger.info(f"Successfully downloaded {len(sequences)} sequences total")
        return sequences
    
    def extract_metadata(self, seq_record):
        """
        Extract metadata from a sequence record
        
        Args:
            seq_record: BioPython SeqRecord object
            
        Returns:
            dict: Metadata dictionary
        """
        metadata = {
            'accession': seq_record.id.split('.')[0] if '.' in seq_record.id else seq_record.id,
            'description': seq_record.description[:200],  # Truncate long descriptions
            'length': len(seq_record.seq),
            'date': None,
            'country': 'Unknown',
            'host': 'Unknown',
            'segment': 'Unknown',
            'subtype': 'H5N1',
            'strain': 'Unknown'
        }
        
        # Parse features for additional metadata
        for feature in seq_record.features:
            if feature.type == "source":
                qualifiers = feature.qualifiers
                
                # Extract collection date
                if "collection_date" in qualifiers:
                    metadata['date'] = qualifiers["collection_date"][0]
                
                # Extract country/location
                if "country" in qualifiers:
                    country_info = qualifiers["country"][0]
                    metadata['country'] = country_info.split(':')[0] if ':' in country_info else country_info
                
                # Extract host information
                if "host" in qualifiers:
                    metadata['host'] = qualifiers["host"][0]
                
                # Extract strain information
                if "strain" in qualifiers:
                    metadata['strain'] = qualifiers["strain"][0]
        
        # Try to determine segment from description
        description = seq_record.description.lower()
        if any(term in description for term in ["segment 1", "pb2", "polymerase basic 2"]):
            metadata['segment'] = "PB2"
        elif any(term in description for term in ["segment 2", "pb1", "polymerase basic 1"]):
            metadata['segment'] = "PB1"
        elif any(term in description for term in ["segment 3", "pa", "polymerase acidic"]):
            metadata['segment'] = "PA"
        elif any(term in description for term in ["segment 4", "ha", "hemagglutinin"]):
            metadata['segment'] = "HA"
        elif any(term in description for term in ["segment 5", "np", "nucleoprotein"]):
            metadata['segment'] = "NP"
        elif any(term in description for term in ["segment 6", "na", "neuraminidase"]):
            metadata['segment'] = "NA"
        elif any(term in description for term in ["segment 7", "m", "matrix"]):
            metadata['segment'] = "M"
        elif any(term in description for term in ["segment 8", "ns", "nonstructural"]):
            metadata['segment'] = "NS"
        
        return metadata
    
    def save_sequences_to_fasta(self, sequences, filename=None):
        """
        Save sequences to FASTA file
        
        Args:
            sequences (list): List of SeqRecord objects
            filename (str): Output filename
        """
        if filename is None:
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            filename = f"h5n1_sequences_{timestamp}.fasta"
        
        output_path = os.path.join("data", filename)
        os.makedirs("data", exist_ok=True)
        
        with open(output_path, "w") as output_file:
            SeqIO.write(sequences, output_file, "fasta")
        
        logger.info(f"Saved {len(sequences)} sequences to {output_path}")
        return output_path
    
    def create_metadata_summary(self, sequences):
        """
        Create a summary of downloaded sequence metadata
        
        Args:
            sequences (list): List of SeqRecord objects
            
        Returns:
            pandas.DataFrame: Summary statistics
        """
        metadata_list = []
        for seq in sequences:
            metadata_list.append(self.extract_metadata(seq))
        
        df = pd.DataFrame(metadata_list)
        
        # Create summary statistics
        summary = {
            'total_sequences': len(df),
            'unique_countries': df['country'].nunique(),
            'unique_hosts': df['host'].nunique(),
            'segments_breakdown': df['segment'].value_counts().to_dict(),
            'countries_breakdown': df['country'].value_counts().head(10).to_dict(),
            'hosts_breakdown': df['host'].value_counts().head(10).to_dict(),
            'date_range': {
                'earliest': df['date'].min() if not df['date'].isnull().all() else 'Unknown',
                'latest': df['date'].max() if not df['date'].isnull().all() else 'Unknown'
            }
        }
        
        return df, summary


def test_downloader():
    """
    Test function for the H5N1 downloader
    """
    print("🧪 Testing H5N1 Data Downloader")
    print("=" * 60)
    
    try:
        # Test configuration first
        print("📋 Testing configuration...")
        Config.validate()
        
        # Initialize downloader
        print("🔌 Initializing downloader...")
        downloader = H5N1DataDownloader()
        
        # Search for recent H5N1 sequences (limit to 20 for testing)
        print("🔍 Searching for H5N1 sequences (limited to 20 for testing)...")
        search_results = downloader.search_h5n1_sequences(
            start_date="2024/12/01",
            max_results=20
        )
        
        print(f"📊 Found {len(search_results['IdList'])} sequences")
        
        if search_results['IdList']:
            # Download first few sequences
            print("⬇️  Downloading sequences...")
            sequences = downloader.download_sequence_batch(
                search_results['IdList'][:5]  # Just first 5 for testing
            )
            
            if sequences:
                print(f"✅ Downloaded {len(sequences)} sequences successfully!")
                
                # Show metadata for first sequence
                print("\n📋 Sample metadata from first sequence:")
                metadata = downloader.extract_metadata(sequences[0])
                for key, value in metadata.items():
                    print(f"   {key}: {value}")
                
                # Create summary
                print("\n📊 Creating metadata summary...")
                df, summary = downloader.create_metadata_summary(sequences)
                print(f"   - Total sequences: {summary['total_sequences']}")
                print(f"   - Unique countries: {summary['unique_countries']}")
                print(f"   - Unique hosts: {summary['unique_hosts']}")
                print(f"   - Segments: {summary['segments_breakdown']}")
                
                # Save to file
                print("\n💾 Saving sequences to FASTA...")
                fasta_path = downloader.save_sequences_to_fasta(sequences, "test_sequences.fasta")
                print(f"   Saved to: {fasta_path}")
                
                print("\n🎉 Test completed successfully!")
                print("\nNext steps:")
                print("1. Run mutation detection on downloaded sequences")
                print("2. Build the surveillance dashboard")
                print("3. Set up automated daily downloads")
                
            else:
                print("⚠️  No sequences were downloaded")
        else:
            print("ℹ️  No sequences found for the specified date range")
            print("   Try expanding the date range or checking your search terms")
            
    except Exception as e:
        print(f"❌ Test failed: {e}")
        import traceback
        traceback.print_exc()


if __name__ == "__main__":
    test_downloader()
