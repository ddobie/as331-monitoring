from pathlib import Path

def run_check(in_dir):
    for component_path in in_dir.glob("*.components.xml"):
        #print(component_path)
        island_path = component_path.parent / component_path.name.replace('.components.', '.islands.')
        
        if not island_path.is_file():
            print(island_path)

in_dir = Path('/import/vera2/ddob1600/AS331/archival_data/deep_archival_data')
run_check(in_dir)
