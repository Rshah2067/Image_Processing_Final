# Running the project
To run the star tracker start by switching to the star tracker directory, creating a python virtual environment, and installing the pip dependencies:
```
cd Star_Tracker
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install requirements.txt
```

Next, pull the star database:
```
python3 hipparos_retrival.py
```

Then create the synthetic test data:
```
python3 data_synthesizer.py
```

Finally, test the detection algorithm:
```
python3 star_detector.py
````

Ensure that you have an up-to-date Python interpreter on your system to avoid unsupported features.
