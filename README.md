# Data Center Proximity and Surface Water Quality
A two-person college project (MCA, Data Science Fundamentals). It asks whether water-quality monitoring stations near data centers show different readings from stations farther away.

## Data
- CPCB surface-water monitoring records, 2021 (13,822 cleaned readings)
- A data center register, with approximate (locality-level) coordinates
- Study area: 2,428 readings from 331 stations within 50 km of a site
- The workbook was prepared with help from AI tools (ChatGPT and Claude) using CPCB 2021 records and a data center register. Site coordinates are approximate and not fully verified.

## Findings
- Median dissolved oxygen: 3.82 mg/L within 10 km, 5.63 mg/L at 25-50 km (Mann-Whitney p = 0.000046)
- By region, the gap is significant in Mumbai but not in Delhi-NCR; other regions have too few stations to test
- No significant difference in pH

## Limitations
This shows an association, not causation. Sewage, flow and temperature also affect dissolved oxygen. Coordinates are approximate, and only one year of data is used.

## Run it
    pip install -r requirements.txt
    jupyter notebook DSF_PROJECT_FINAL.ipynb

**Dashboard:** open `index.html` in a browser (needs internet) and upload `DataCenter_SurfaceWater_Project.xlsx`.
