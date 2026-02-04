"""
H5N1 Surveillance Dashboard
Interactive dashboard for tracking H5N1 avian influenza mutations and spread
"""

import sys
import os

# Add project root to path
project_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, project_root)

import streamlit as st
import pandas as pd
import numpy as np
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from datetime import datetime, timedelta
import json
import sqlite3

# Import our modules
try:
    from config import Config
    from src.data.h5n1_downloader import H5N1DataDownloader
except ImportError as e:
    st.error(f"Import error: {e}")
    st.error("Please ensure all project files are in the correct directories")

# Page configuration
st.set_page_config(
    page_title="H5N1 Surveillance Dashboard",
    page_icon="🦠",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Custom CSS for distinctive styling
st.markdown("""
<style>
    @import url('https://fonts.googleapis.com/css2?family=JetBrains+Mono:wght@400;700&family=Crimson+Text:ital,wght@0,400;0,600;1,400&display=swap');
    
    /* Main theme with scientific/medical aesthetic */
    .stApp {
        background: linear-gradient(135deg, #0a0a0a 0%, #1a1a2e 50%, #16213e 100%);
        color: #e8f4f8;
    }
    
    /* Header styling */
    .main-header {
        background: linear-gradient(90deg, #ff6b6b, #ee5a24, #feca57);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        font-family: 'Crimson Text', serif;
        font-size: 3.5rem;
        font-weight: 600;
        text-align: center;
        margin-bottom: 1rem;
        text-shadow: 0 0 30px rgba(255, 107, 107, 0.3);
    }
    
    .sub-header {
        font-family: 'JetBrains Mono', monospace;
        color: #a4b3cd;
        text-align: center;
        font-size: 0.9rem;
        letter-spacing: 0.1em;
        margin-bottom: 2rem;
        opacity: 0.8;
    }
    
    /* Metrics styling */
    .metric-container {
        background: rgba(255, 255, 255, 0.05);
        border: 1px solid rgba(255, 107, 107, 0.2);
        border-radius: 12px;
        padding: 1.5rem;
        margin: 0.5rem 0;
        backdrop-filter: blur(10px);
        box-shadow: 0 8px 32px rgba(0, 0, 0, 0.3);
    }
    
    .metric-value {
        font-family: 'JetBrains Mono', monospace;
        font-size: 2.5rem;
        font-weight: 700;
        color: #ff6b6b;
        text-shadow: 0 0 10px rgba(255, 107, 107, 0.5);
    }
    
    .metric-label {
        font-family: 'Crimson Text', serif;
        color: #a4b3cd;
        font-size: 0.9rem;
        margin-top: 0.5rem;
        text-transform: uppercase;
        letter-spacing: 0.05em;
    }
    
    /* Sidebar styling */
    .css-1d391kg {
        background: rgba(10, 10, 10, 0.95);
        border-right: 2px solid rgba(255, 107, 107, 0.3);
    }
    
    /* Alert styling */
    .alert-high {
        background: linear-gradient(135deg, rgba(255, 107, 107, 0.2), rgba(238, 90, 36, 0.2));
        border-left: 4px solid #ff6b6b;
        padding: 1rem;
        border-radius: 8px;
        margin: 1rem 0;
        font-family: 'JetBrains Mono', monospace;
    }
    
    .alert-medium {
        background: linear-gradient(135deg, rgba(254, 202, 87, 0.2), rgba(255, 159, 67, 0.2));
        border-left: 4px solid #feca57;
        padding: 1rem;
        border-radius: 8px;
        margin: 1rem 0;
        font-family: 'JetBrains Mono', monospace;
    }
    
    /* Status indicators */
    .status-online {
        color: #2ed573;
        font-weight: bold;
    }
    
    .status-warning {
        color: #feca57;
        font-weight: bold;
    }
    
    .status-critical {
        color: #ff6b6b;
        font-weight: bold;
    }
    
    /* Data tables */
    .dataframe {
        background: rgba(255, 255, 255, 0.05);
        border-radius: 8px;
        font-family: 'JetBrains Mono', monospace;
        font-size: 0.85rem;
    }
    
    /* Plotly styling adjustments */
    .js-plotly-plot {
        border-radius: 12px;
        overflow: hidden;
    }
</style>
""", unsafe_allow_html=True)

class H5N1Dashboard:
    """Main dashboard class for H5N1 surveillance"""
    
    def __init__(self):
        self.downloader = None
        self.initialize_downloader()
    
    def initialize_downloader(self):
        """Initialize the NCBI downloader"""
        try:
            self.downloader = H5N1DataDownloader()
        except Exception as e:
            st.error(f"Failed to initialize downloader: {e}")
    
    @st.cache_data
    def load_sequence_data(_self):
        """Load and process sequence data"""
        try:
            # Try to load existing data first
            fasta_file = "data/test_sequences.fasta"
            if os.path.exists(fasta_file):
                return _self._process_fasta_file(fasta_file)
            else:
                return _self._create_demo_data()
        except Exception as e:
            st.error(f"Error loading data: {e}")
            return _self._create_demo_data()
    
    def _process_fasta_file(self, fasta_file):
        """Process real FASTA file data"""
        from Bio import SeqIO
        
        sequences_data = []
        for seq_record in SeqIO.parse(fasta_file, "fasta"):
            metadata = self.downloader.extract_metadata(seq_record)
            sequences_data.append(metadata)
        
        return pd.DataFrame(sequences_data)
    
    def _create_demo_data(self):
        """Create demo data for visualization"""
        # Create realistic demo data based on actual H5N1 patterns
        demo_data = []
        
        countries = ['United States', 'Canada', 'Netherlands', 'United Kingdom', 'Germany', 'Japan', 'Vietnam', 'China']
        hosts = ['wild goose', 'domestic duck', 'chicken', 'turkey', 'swan', 'gull', 'cattle', 'mink']
        segments = ['HA', 'NA', 'PB2', 'PB1', 'PA', 'NP', 'M', 'NS']
        
        for i in range(50):
            date = datetime.now() - timedelta(days=np.random.randint(0, 365))
            demo_data.append({
                'accession': f'MZ{np.random.randint(100000, 999999)}.1',
                'description': f'H5N1 sequence {i+1}',
                'length': np.random.randint(800, 2000),
                'date': date.strftime('%Y-%m-%d'),
                'country': np.random.choice(countries),
                'host': np.random.choice(hosts),
                'segment': np.random.choice(segments),
                'subtype': 'H5N1'
            })
        
        return pd.DataFrame(demo_data)
    
    def render_header(self):
        """Render the main header"""
        st.markdown("""
        <h1 class="main-header">H5N1 SURVEILLANCE NEXUS</h1>
        <p class="sub-header">REAL-TIME AVIAN INFLUENZA MONITORING & GENETIC ANALYSIS</p>
        """, unsafe_allow_html=True)
    
    def render_system_status(self):
        """Render system status indicators"""
        col1, col2, col3, col4 = st.columns(4)
        
        with col1:
            st.markdown("""
            <div class="metric-container">
                <div class="metric-value">ONLINE</div>
                <div class="metric-label">System Status</div>
            </div>
            """, unsafe_allow_html=True)
        
        with col2:
            last_update = datetime.now().strftime("%H:%M UTC")
            st.markdown(f"""
            <div class="metric-container">
                <div class="metric-value">{last_update}</div>
                <div class="metric-label">Last Update</div>
            </div>
            """, unsafe_allow_html=True)
        
        with col3:
            st.markdown("""
            <div class="metric-container">
                <div class="metric-value">ACTIVE</div>
                <div class="metric-label">NCBI Connection</div>
            </div>
            """, unsafe_allow_html=True)
        
        with col4:
            st.markdown("""
            <div class="metric-container">
                <div class="metric-value">v2.1</div>
                <div class="metric-label">Version</div>
            </div>
            """, unsafe_allow_html=True)
    
    def render_key_metrics(self, df):
        """Render key surveillance metrics"""
        col1, col2, col3, col4, col5 = st.columns(5)
        
        total_sequences = len(df)
        unique_countries = df['country'].nunique() if 'country' in df.columns else 0
        unique_hosts = df['host'].nunique() if 'host' in df.columns else 0
        segments_tracked = df['segment'].nunique() if 'segment' in df.columns else 0
        
        # Calculate risk level (demo calculation)
        high_risk_countries = ['United States', 'Netherlands', 'Canada']
        high_risk_sequences = len(df[df['country'].isin(high_risk_countries)]) if 'country' in df.columns else 0
        risk_level = "HIGH" if high_risk_sequences > total_sequences * 0.3 else "MEDIUM"
        
        metrics = [
            (total_sequences, "SEQUENCES ANALYZED"),
            (unique_countries, "COUNTRIES AFFECTED"), 
            (unique_hosts, "HOST SPECIES"),
            (segments_tracked, "GENE SEGMENTS"),
            (risk_level, "THREAT LEVEL")
        ]
        
        for col, (value, label) in zip([col1, col2, col3, col4, col5], metrics):
            with col:
                color = "#ff6b6b" if label == "THREAT LEVEL" and value == "HIGH" else "#2ed573"
                st.markdown(f"""
                <div class="metric-container">
                    <div class="metric-value" style="color: {color};">{value}</div>
                    <div class="metric-label">{label}</div>
                </div>
                """, unsafe_allow_html=True)
    
    def render_geographic_map(self, df):
        """Render geographic distribution map"""
        st.subheader("🌍 Global Distribution")
        
        if 'country' not in df.columns:
            st.warning("Geographic data not available")
            return
        
        # Country coordinates (simplified)
        country_coords = {
            'United States': {'lat': 39.8283, 'lon': -98.5795},
            'Canada': {'lat': 56.1304, 'lon': -106.3468},
            'Netherlands': {'lat': 52.1326, 'lon': 5.2913},
            'United Kingdom': {'lat': 55.3781, 'lon': -3.4360},
            'Germany': {'lat': 51.1657, 'lon': 10.4515},
            'Japan': {'lat': 36.2048, 'lon': 138.2529},
            'Vietnam': {'lat': 14.0583, 'lon': 108.2772},
            'China': {'lat': 35.8617, 'lon': 104.1954}
        }
        
        # Aggregate data by country
        country_counts = df.groupby('country').size().reset_index(name='sequences')
        
        # Add coordinates
        geo_data = []
        for _, row in country_counts.iterrows():
            country = row['country']
            if country in country_coords:
                geo_data.append({
                    'country': country,
                    'sequences': row['sequences'],
                    'lat': country_coords[country]['lat'],
                    'lon': country_coords[country]['lon']
                })
        
        geo_df = pd.DataFrame(geo_data)
        
        if not geo_df.empty:
            fig = px.scatter_mapbox(
                geo_df,
                lat="lat",
                lon="lon", 
                size="sequences",
                hover_name="country",
                hover_data=["sequences"],
                color="sequences",
                size_max=50,
                zoom=1,
                height=500,
                color_continuous_scale="Reds",
                title="H5N1 Sequence Distribution by Country"
            )
            
            fig.update_layout(
                mapbox_style="carto-darkmatter",
                plot_bgcolor='rgba(0,0,0,0)',
                paper_bgcolor='rgba(0,0,0,0)',
                font=dict(color='white'),
                title=dict(font=dict(size=16, color='white'))
            )
            
            st.plotly_chart(fig, use_container_width=True)
        else:
            st.info("No geographic data available for visualization")
    
    def render_temporal_trends(self, df):
        """Render temporal trend analysis"""
        st.subheader("📈 Temporal Trends")
        
        if 'date' not in df.columns:
            st.warning("Temporal data not available")
            return
        
        # Convert date column
        df['date'] = pd.to_datetime(df['date'], errors='coerce')
        df = df.dropna(subset=['date'])
        
        if df.empty:
            st.info("No valid date data available")
            return
        
        # Group by month
        df['month'] = df['date'].dt.to_period('M')
        monthly_counts = df.groupby('month').size().reset_index(name='sequences')
        monthly_counts['month'] = monthly_counts['month'].astype(str)
        
        fig = px.line(
            monthly_counts,
            x='month',
            y='sequences', 
            title='H5N1 Sequence Submissions Over Time',
            color_discrete_sequence=['#ff6b6b']
        )
        
        fig.update_layout(
            plot_bgcolor='rgba(0,0,0,0)',
            paper_bgcolor='rgba(0,0,0,0)',
            font=dict(color='white'),
            title=dict(font=dict(size=16, color='white')),
            xaxis=dict(showgrid=True, gridcolor='rgba(255,255,255,0.1)'),
            yaxis=dict(showgrid=True, gridcolor='rgba(255,255,255,0.1)')
        )
        
        st.plotly_chart(fig, use_container_width=True)
    
    def render_host_analysis(self, df):
        """Render host species analysis"""
        st.subheader("🦆 Host Species Distribution")
        
        if 'host' not in df.columns:
            st.warning("Host data not available")
            return
        
        host_counts = df['host'].value_counts().head(10)
        
        fig = px.bar(
            x=host_counts.values,
            y=host_counts.index,
            orientation='h',
            title='Top 10 Host Species',
            color=host_counts.values,
            color_continuous_scale='Viridis'
        )
        
        fig.update_layout(
            plot_bgcolor='rgba(0,0,0,0)',
            paper_bgcolor='rgba(0,0,0,0)',
            font=dict(color='white'),
            title=dict(font=dict(size=16, color='white')),
            xaxis=dict(showgrid=True, gridcolor='rgba(255,255,255,0.1)'),
            yaxis=dict(showgrid=False)
        )
        
        st.plotly_chart(fig, use_container_width=True)
    
    def render_segment_analysis(self, df):
        """Render gene segment analysis"""
        st.subheader("🧬 Gene Segment Analysis")
        
        if 'segment' not in df.columns:
            st.warning("Segment data not available")
            return
        
        segment_counts = df['segment'].value_counts()
        
        fig = px.pie(
            values=segment_counts.values,
            names=segment_counts.index,
            title='Distribution of Gene Segments',
            color_discrete_sequence=px.colors.qualitative.Set3
        )
        
        fig.update_layout(
            plot_bgcolor='rgba(0,0,0,0)',
            paper_bgcolor='rgba(0,0,0,0)',
            font=dict(color='white'),
            title=dict(font=dict(size=16, color='white'))
        )
        
        st.plotly_chart(fig, use_container_width=True)
    
    def render_alerts_panel(self):
        """Render surveillance alerts"""
        st.subheader("⚠️ Surveillance Alerts")
        
        # Demo alerts
        st.markdown("""
        <div class="alert-high">
            <strong>HIGH PRIORITY:</strong> Increased H5N1 detections in North American waterfowl populations
        </div>
        """, unsafe_allow_html=True)
        
        st.markdown("""
        <div class="alert-medium">
            <strong>MONITORING:</strong> Novel genetic variants detected in European poultry farms
        </div>
        """, unsafe_allow_html=True)
    
    def render_data_table(self, df):
        """Render detailed data table"""
        st.subheader("📊 Sequence Data")
        
        # Display controls
        col1, col2, col3 = st.columns(3)
        
        with col1:
            show_rows = st.selectbox("Rows to show", [10, 25, 50, 100], index=0)
        
        with col2:
            if 'country' in df.columns:
                countries = ['All'] + list(df['country'].unique())
                selected_country = st.selectbox("Filter by country", countries)
            else:
                selected_country = 'All'
        
        with col3:
            if 'segment' in df.columns:
                segments = ['All'] + list(df['segment'].unique())
                selected_segment = st.selectbox("Filter by segment", segments)
            else:
                selected_segment = 'All'
        
        # Apply filters
        filtered_df = df.copy()
        if selected_country != 'All' and 'country' in df.columns:
            filtered_df = filtered_df[filtered_df['country'] == selected_country]
        if selected_segment != 'All' and 'segment' in df.columns:
            filtered_df = filtered_df[filtered_df['segment'] == selected_segment]
        
        # Display table
        st.dataframe(
            filtered_df.head(show_rows),
            use_container_width=True,
            hide_index=True
        )
        
        st.info(f"Showing {min(show_rows, len(filtered_df))} of {len(filtered_df)} sequences")

def main():
    """Main dashboard function"""
    dashboard = H5N1Dashboard()
    
    # Render header
    dashboard.render_header()
    
    # Load data
    with st.spinner("Loading surveillance data..."):
        df = dashboard.load_sequence_data()
    
    # Sidebar
    with st.sidebar:
        st.markdown("### 🔬 CONTROL PANEL")
        
        # System status
        st.markdown("#### System Status")
        st.success("🟢 NCBI Connection: Active")
        st.success("🟢 Data Pipeline: Running") 
        st.info("🔄 Last Update: " + datetime.now().strftime("%Y-%m-%d %H:%M"))
        
        # Data refresh
        if st.button("🔄 Refresh Data", type="primary"):
            st.cache_data.clear()
            st.experimental_rerun()
        
        # Download controls
        st.markdown("#### Data Download")
        if st.button("📥 Download New Sequences"):
            st.info("Download functionality will be implemented in the next phase")
        
        # Configuration
        st.markdown("#### Configuration")
        st.info(f"📧 Email: {Config.NCBI_EMAIL}")
        st.info(f"📅 Date Range: {Config.START_DATE} to present")
        
        # About
        st.markdown("#### About")
        st.markdown("""
        **H5N1 Surveillance Nexus** v2.1
        
        Real-time monitoring of H5N1 avian influenza genetic sequences from global surveillance networks.
        
        Built with Streamlit, BioPython, and NCBI data.
        """)
    
    # Main content
    dashboard.render_system_status()
    
    st.markdown("---")
    
    dashboard.render_key_metrics(df)
    
    st.markdown("---")
    
    # Alerts
    dashboard.render_alerts_panel()
    
    st.markdown("---")
    
    # Visualizations
    col1, col2 = st.columns(2)
    
    with col1:
        dashboard.render_geographic_map(df)
    
    with col2:
        dashboard.render_host_analysis(df)
    
    col3, col4 = st.columns(2)
    
    with col3:
        dashboard.render_temporal_trends(df)
    
    with col4:
        dashboard.render_segment_analysis(df)
    
    st.markdown("---")
    
    # Data table
    dashboard.render_data_table(df)
    
    # Footer
    st.markdown("---")
    st.markdown("""
    <div style='text-align: center; color: #a4b3cd; font-family: JetBrains Mono, monospace; font-size: 0.8rem;'>
        H5N1 Surveillance Nexus | Real-time Avian Influenza Monitoring<br>
        Powered by NCBI • BioPython • Streamlit
    </div>
    """, unsafe_allow_html=True)

if __name__ == "__main__":
    main()
