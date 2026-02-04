# H5N1 Tracker Configuration
import os
from datetime import datetime

class Config:
    """Configuration settings for H5N1 Mutation Tracker"""
    
    # NCBI API Settings
    NCBI_EMAIL = "tobilawal091@gmail.com"
    NCBI_API_KEY = "40af60336eacca3511dca570efbf69a44109"  # Optional: Get from NCBI for higher rate limits
    
    # Database settings
    DATABASE_PATH = "data/h5n1_surveillance.db"
    BACKUP_DATABASE = True
    
    # Data collection settings
    START_DATE = "2009/04/01"
    END_DATE = datetime.now().strftime("%Y/%m/%d")
    MAX_SEQUENCES_PER_SEARCH = 1000
    BATCH_SIZE = 50
    DOWNLOAD_DELAY = 0.5  # seconds between batches
    
    # Critical mutations to track
    CRITICAL_MUTATIONS = {
        'PB2': {
            'E627K': {'significance': 'Mammalian adaptation', 'risk_level': 'HIGH'},
            'D701N': {'significance': 'Mammalian adaptation', 'risk_level': 'HIGH'}, 
            'M631L': {'significance': 'Mammalian adaptation', 'risk_level': 'HIGH'},
            'A588V': {'significance': 'Virulence', 'risk_level': 'MEDIUM'},
            'T271A': {'significance': 'Host range', 'risk_level': 'MEDIUM'}
        },
        'HA': {
            'Q226L': {'significance': 'Human receptor binding', 'risk_level': 'HIGH'},
            'G228S': {'significance': 'Human receptor binding', 'risk_level': 'HIGH'},
            'T318I': {'significance': 'Antigenic drift', 'risk_level': 'MEDIUM'},
            'N154D': {'significance': 'Glycosylation loss', 'risk_level': 'MEDIUM'}
        },
        'NA': {
            'H274Y': {'significance': 'Oseltamivir resistance', 'risk_level': 'HIGH'},
            'N294S': {'significance': 'Zanamivir resistance', 'risk_level': 'MEDIUM'}
        },
        'NS1': {
            'D92E': {'significance': 'IFN antagonism', 'risk_level': 'MEDIUM'},
            'P42S': {'significance': 'Host adaptation', 'risk_level': 'LOW'}
        }
    }
    
    # Geographic regions of interest
    FOCUS_REGIONS = [
        "United States",
        "Canada", 
        "United Kingdom",
        "Netherlands",
        "Germany",
        "Japan",
        "South Korea",
        "Australia"
    ]
    
    # Dashboard settings
    DASHBOARD_PORT = 8501
    DASHBOARD_HOST = "localhost"
    
    # Alert settings
    HIGH_RISK_THRESHOLD = 0.8
    ALERT_EMAIL = None  # Optional: Email for alerts
    
    # File paths
    LOG_FILE = "logs/h5n1_tracker.log"
    REFERENCE_SEQUENCES_DIR = "data/reference_sequences"
    OUTPUT_DIR = "data/outputs"
    
    @classmethod
    def validate(cls):
        """Check if configuration is valid"""
        errors = []
        
        if not cls.NCBI_EMAIL or cls.NCBI_EMAIL == "your_email@example.com":
            errors.append("Please provide a valid NCBI_EMAIL address")
        
        # Create required directories
        directories = [
            "data",
            "logs", 
            cls.REFERENCE_SEQUENCES_DIR,
            cls.OUTPUT_DIR
        ]
        
        for directory in directories:
            os.makedirs(directory, exist_ok=True)
        
        if errors:
            print("❌ Configuration errors:")
            for error in errors:
                print(f"   - {error}")
            return False
        else:
            print("✅ Configuration is valid")
            return True
    
    @classmethod
    def get_search_term(cls, additional_filters=""):
        """
        Generate NCBI search term for H5N1 sequences
        
        Args:
            additional_filters (str): Additional search filters
            
        Returns:
            str: Formatted search term
        """
        base_term = (
            f'("Influenza A virus"[Organism] AND '
            f'(H5N1[All Fields] OR "H5N1"[All Fields]) AND '
            f'"{cls.START_DATE}"[Publication Date]:"{cls.END_DATE}"[Publication Date])'
        )
        
        if additional_filters:
            base_term = f"({base_term}) AND ({additional_filters})"
        
        return base_term


if __name__ == "__main__":
    # Test configuration
    print("🔧 Testing H5N1 Tracker Configuration")
    print("=" * 50)
    
    Config.validate()
    
    print(f"📅 Date range: {Config.START_DATE} to {Config.END_DATE}")
    print(f"🔍 Search term: {Config.get_search_term()}")
    print(f"🧬 Tracking {sum(len(mutations) for mutations in Config.CRITICAL_MUTATIONS.values())} critical mutations")
    print(f"🌍 Focus regions: {len(Config.FOCUS_REGIONS)} countries/regions")