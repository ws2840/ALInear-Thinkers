import requests
import pandas as pd

#GDP
countries = "USA;GBR;DEU;FRA;JPN;CAN;ITA;AUS;KOR;SGP;CHN;IND;BRA;MEX;IDN;ZAF;NGA;EGY;VNM;KEN"
url = f"https://api.worldbank.org/v2/country/{countries}/indicator/NY.GDP.MKTP.CD"
params = {"format": "json", "date": "2011:2025", "per_page": 500}

resp = requests.get(url, params=params).json()
data = resp[1]  
gdp_df = pd.DataFrame([{"country": d["country"]["value"], "iso3": d["countryiso3code"],
                     "year": d["date"], "gdp_usd": d["value"]} for d in data])
gdp_df.to_csv("gdp_2011_2025.csv", index=False)
print(gdp_df.head())

#Data Structure
indicators = {
    "SP.POP.0014.TO.ZS": "age_0_14_pct",
    "SP.POP.1564.TO.ZS": "age_15_64_pct",
    "SP.POP.65UP.TO.ZS": "age_65_plus_pct"
}

all_data = []
for code, name in indicators.items():
    url = f"https://api.worldbank.org/v2/country/{countries}/indicator/{code}"
    params = {"format": "json", "date": "2011:2025", "per_page": 500}
    resp = requests.get(url, params=params).json()
    for d in resp[1]:
        if d["value"] is not None:
            all_data.append({
                "country": d["country"]["value"],
                "iso3": d["countryiso3code"],
                "year": d["date"],
                "indicator": name,
                "value_pct": d["value"]
            })

df = pd.DataFrame(all_data)
age_df = df.pivot_table(index=["country", "iso3", "year"], columns="indicator", values="value_pct").reset_index()
print(age_df.head(100))

#population
url = f"https://api.worldbank.org/v2/country/{countries}/indicator/SP.POP.TOTL?date=2011:2025&format=json&per_page=10000"

response = requests.get(url)
data = response.json()

# for API,[0] is the page info, [1] is the data we want
records = data[1]
df = pd.DataFrame(records)

# save the data of countrycode, date and value then rename
population_df = df[['countryiso3code', 'date', 'value']].rename(
    columns={'countryiso3code': 'country_code', 'date': 'year', 'value': 'population'}
)

import os
#save
folder_path = r"C:\Users\SUNCHENGYU\Desktop\5205\final project\final_data_grab_files"   # Windows
# folder_path = "/home/user/your_folder"  # Linux/Mac
file_path = os.path.join(folder_path, "GDP_year.csv")
df.to_csv(file_path, index=False, encoding="utf-8-sig")

file_path = os.path.join(folder_path, "ageStructure_year.csv")
age_df.to_csv(file_path, index=False, encoding="utf-8-sig")

file_path = os.path.join(folder_path, "population_year.csv")
population_df.to_csv(file_path, index=False, encoding="utf-8-sig")
