# H5N1 Tracker Project Structure Setup - PowerShell Version
# Run this script to create the project directory structure

Write-Host "Creating H5N1 Tracker project structure..." -ForegroundColor Green

# Create main directories
$directories = @(
    "src",
    "src\data",
    "src\analysis", 
    "src\dashboard",
    "src\utils",
    "data",
    "data\reference_sequences",
    "data\mutation_database",
    "tests",
    "docs",
    "examples",
    "config",
    "logs"
)

foreach ($dir in $directories) {
    if (!(Test-Path $dir)) {
        New-Item -ItemType Directory -Path $dir -Force | Out-Null
        Write-Host "✓ Created: $dir" -ForegroundColor Cyan
    } else {
        Write-Host "✓ Exists: $dir" -ForegroundColor Yellow
    }
}

# Create __init__.py files
$initFiles = @(
    "src\__init__.py",
    "src\data\__init__.py",
    "src\analysis\__init__.py", 
    "src\dashboard\__init__.py",
    "src\utils\__init__.py",
    "tests\__init__.py"
)

foreach ($initFile in $initFiles) {
    if (!(Test-Path $initFile)) {
        '"""H5N1 Tracker package"""' | Out-File -FilePath $initFile -Encoding utf8
        Write-Host "✓ Created: $initFile" -ForegroundColor Cyan
    }
}

Write-Host "`n🎉 Project structure created successfully!" -ForegroundColor Green
Write-Host "`nNext steps:" -ForegroundColor White
Write-Host "1. Install packages: python -m pip install biopython pandas numpy plotly dash streamlit requests beautifulsoup4 scipy scikit-learn" -ForegroundColor White
Write-Host "2. Update your email in config.py" -ForegroundColor White
Write-Host "3. Start building the data downloader" -ForegroundColor White
