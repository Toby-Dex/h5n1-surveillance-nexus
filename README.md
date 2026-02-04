# 🦠 H5N1 Surveillance Nexus

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![BioPython](https://img.shields.io/badge/BioPython-1.81+-green.svg)](https://biopython.org/)
[![Status: Active](https://img.shields.io/badge/Status-Active-brightgreen.svg)]()

**Real-time surveillance and analysis of H5N1 avian influenza mutations using NCBI sequence data.**

> 🔬 Advanced genomic surveillance system for tracking H5N1 mutations and geographic spread, built for public health monitoring and research applications.

## 🎯 Key Features

- **🔍 Automated Data Pipeline**: Downloads H5N1 sequences from NCBI daily
- **🧬 Mutation Detection**: Identifies concerning mutations linked to mammalian adaptation
- **📊 Interactive Dashboard**: Real-time visualization of global mutation patterns  
- **🌍 Geographic Tracking**: Maps viral spread across countries and regions
- **⚠️ Alert System**: Automated notifications for high-risk variants
- **📈 Temporal Analysis**: Tracks mutation emergence over time
- **🦆 Host Analysis**: Monitors cross-species transmission patterns

## 🚀 Quick Start

### Installation

```bash
# Clone the repository
git clone https://github.com/yourusername/h5n1-surveillance-nexus.git
cd h5n1-surveillance-nexus

# Install dependencies
pip install -r requirements.txt

# Configure your NCBI email (required)
cp config_template.py config.py
# Edit config.py and add your email address
```

### Basic Usage

```python
# Run surveillance analysis
python quick_surveillance.py

# Launch interactive dashboard
# Open h5n1_live_dashboard.html in your browser
```

## 📊 Dashboard Preview

![H5N1 Dashboard](docs/dashboard_preview.png)

*Professional surveillance interface showing real-time H5N1 data analysis*

## 🧬 Critical Mutations Tracked

### High-Risk Mutations
- **PB2 E627K/D701N/M631L**: Mammalian adaptation markers
- **HA Q226L/G228S**: Human receptor binding changes
- **NA H274Y**: Oseltamivir resistance

### Medium-Risk Mutations  
- **PB2 A588V**: Enhanced virulence
- **HA T318I**: Antigenic drift markers
- **NS1 D92E**: Interferon antagonism

## 📈 System Architecture

```
┌─────────────────┐    ┌──────────────────┐    ┌─────────────────┐
│   NCBI API      │───▶│  Data Pipeline   │───▶│   Analysis      │
│  (Sequences)    │    │  (BioPython)     │    │  (Mutations)    │
└─────────────────┘    └──────────────────┘    └─────────────────┘
                                │
                                ▼
┌─────────────────┐    ┌──────────────────┐    ┌─────────────────┐
│  Dashboard      │◀───│   Database       │───▶│     Alerts      │
│  (HTML/JS)      │    │   (SQLite)       │    │   (Email/SMS)   │
└─────────────────┘    └──────────────────┘    └─────────────────┘
```

## 📁 Project Structure

```
h5n1-surveillance-nexus/
├── 📄 README.md                    # Project documentation
├── 📄 requirements.txt             # Python dependencies
├── 📄 config.py                    # Configuration settings
├── 📄 quick_surveillance.py        # Main surveillance script
├── 🌐 h5n1_live_dashboard.html     # Interactive dashboard
├── 📁 src/
│   ├── 📁 data/
│   │   └── 📄 h5n1_downloader.py   # NCBI data downloader
│   └── 📁 analysis/
│       └── 📄 mutation_detector.py # Mutation analysis
├── 📁 data/
│   ├── 📁 reference_sequences/     # Reference genomes
│   └── 📁 outputs/                 # Analysis results
└── 📁 docs/                        # Documentation & screenshots
```

## 🔧 Configuration

Update `config.py` with your settings:

```python
class Config:
    # REQUIRED: Your email for NCBI API access
    NCBI_EMAIL = "your.email@example.com"
    
    # Optional: NCBI API key for higher rate limits
    NCBI_API_KEY = "your_api_key_here"
    
    # Data collection settings
    START_DATE = "2024/01/01"
    MAX_SEQUENCES_PER_SEARCH = 1000
    BATCH_SIZE = 50
```

## 📊 Sample Output

### Surveillance Report
```
🦠 H5N1 Quick Surveillance System
==================================================
✅ Configuration is valid
🔍 Downloading H5N1 surveillance data...
📊 Found 30 sequences
⬇️ Downloaded 20 sequences
📋 Extracting metadata...
📊 Generating surveillance report...

🎉 SUCCESS!
📊 Analyzed: 20 sequences
🌍 Countries: 5
⚠️ Alerts: 1

📁 Files created:
   - data/outputs/h5n1_data_20240203_221645.csv
   - data/outputs/h5n1_report_20240203_221645.json
   - data/outputs/h5n1_summary_20240203_221645.html
```

### Interactive Dashboard Features
- **Real-time Metrics**: Live sequence counts and geographic distribution
- **Interactive Maps**: Clickable global H5N1 distribution
- **Temporal Charts**: Time-series analysis of sequence submissions  
- **Host Analysis**: Species breakdown with filtering capabilities
- **Data Tables**: Sortable, searchable sequence information
- **Alert Panels**: Automated risk notifications

## 🌍 Global Impact

This system addresses the **CDC's stated priority**: 
> *"Continued comprehensive surveillance of these viruses in wild birds, poultry, mammals, and people worldwide is critical to determine public health risk"*

### Current Data Coverage
- **2,788+ H5N1 HA sequences** from North America (2024-2025)
- **70+ confirmed human cases** with detailed clinical data
- **682+ timeline entries** across multiple surveillance networks
- **Real-time integration** with WHO Global Influenza Programme

## 🔬 Scientific Applications

### Public Health Agencies
- **Real-time monitoring** of H5N1 evolution
- **Early warning systems** for pandemic preparedness
- **Geographic hotspot identification** for targeted interventions

### Research Institutions
- **Phylogenetic analysis** of viral evolution
- **Host adaptation studies** through mutation tracking
- **Antiviral resistance monitoring** for treatment guidelines

### Veterinary Surveillance
- **Cross-species transmission** monitoring
- **Farm outbreak prediction** through genetic markers
- **Wildlife population health** assessment

## 🤝 Contributing

We welcome contributions! Please see our [Contributing Guidelines](CONTRIBUTING.md).

### Development Setup
```bash
# Fork the repository
git clone https://github.com/yourusername/h5n1-surveillance-nexus.git

# Create a feature branch  
git checkout -b feature/new-analysis

# Make your changes and test
python -m pytest tests/

# Submit a pull request
```

## 📚 Documentation

- [Installation Guide](docs/installation.md)
- [Configuration Reference](docs/configuration.md)
- [API Documentation](docs/api.md)
- [Dashboard User Guide](docs/dashboard.md)
- [Mutation Database](docs/mutations.md)

## 🛡️ Security & Privacy

- **No sensitive data storage**: All sequence data is public NCBI information
- **Rate limiting**: Respects NCBI API usage guidelines
- **Local processing**: Analysis runs entirely on your infrastructure
- **GDPR compliant**: No personal health information collected

## 📄 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## 🙏 Acknowledgments

- **NCBI GenBank** for sequence data access
- **WHO Global Influenza Programme** for surveillance frameworks
- **CDC Influenza Division** for mutation significance data
- **Global.health consortium** for timeline data compilation
- **BioPython community** for genomic analysis tools

## 📞 Support

- **Issues**: [GitHub Issues](https://github.com/yourusername/h5n1-surveillance-nexus/issues)
- **Discussions**: [GitHub Discussions](https://github.com/yourusername/h5n1-surveillance-nexus/discussions)
- **Email**: surveillance@yourdomain.com

## 🌟 Star History

[![Star History Chart](https://api.star-history.com/svg?repos=yourusername/h5n1-surveillance-nexus&type=Date)](https://star-history.com/#yourusername/h5n1-surveillance-nexus&Date)

---

<div align="center">
  <strong>🦠 H5N1 Surveillance Nexus</strong><br>
  <em>Real-time Avian Influenza Monitoring for Global Health Security</em><br><br>
  
  Made with ❤️ for global health surveillance
  
  [🌐 Live Demo](https://yourusername.github.io/h5n1-surveillance-nexus) | 
  [📊 Dashboard](https://yourusername.github.io/h5n1-surveillance-nexus/h5n1_live_dashboard.html) | 
  [📖 Docs](https://yourusername.github.io/h5n1-surveillance-nexus/docs)
</div>
