"""Report integrated geometric volume with the native horizontal area unit."""
import csv


from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from sweep_coverage import ROOT, history, read


def main():
    fixtures=[]
    for mode in ("legacy","verified"):
        with (ROOT/mode/"results.csv").open() as stream:
            for r in csv.DictReader(stream):
                area=Grid().cell_blocks**2
                totals={k.removesuffix("_m")+"_m_blocks2":area*float(r[k]) for k in
                        ("ocean0_m","ocean1_m","continental_m","numerical0_m","numerical1_m",
                         "repair_thickness_m","redistributed_thickness_m","ocean_created_m",
                         "residual_m","error_m")}
                fixtures.append(dict(model=mode,geometry=r["geometry"],dt=r["dt"],
                     drift_x=r["drift_x"],drift_z=r["drift_z"],reference_m_blocks2=area*7000*float(r["expected"]),
                     **totals))
    write_rows(ROOT/"fixture-volumes.csv",fixtures)
    worlds=[]
    for item in read_paths():
        folder=ROOT/item
        area=history(folder)["area_blocks2"]
        stocks=read(folder,"stocks")
        for i,b in enumerate(read(folder,"budget")):
            old,new=stocks[i:i+2]
            terms=dict(subduction=-b["subducted_thickness_m"],ocean_creation=b["ocean_created_m"],
                  other_ocean_loss=-b["unsupported_thickness_m"],collision_input=-b["collision_thickness_m"],
                  collision_return=b["redistributed_thickness_m"],ocean_numeric_loss=-b["ocean_numeric_loss_m"],
                  continent_numeric_loss=-b["continent_numeric_loss_m"],ocean_repair=b["ocean_repair_m"],
                  continent_repair=b["continent_repair_m"])
            for rock in ("ocean","continent"):
                delta=new[rock+"_m"]-old[rock+"_m"]
                residual=delta-b[rock+"_delta_m"]
                assert abs(residual)<.001
                terms[rock+"_end"]=new[rock+"_m"]
                terms[rock+"_start"]=old[rock+"_m"]
                terms[rock+"_residual"]=residual
            worlds.append(dict(folder=item,t=i+1,**{k+"_m_blocks2":v*area for k,v in terms.items()}))
    write_rows(ROOT/"volumes.csv",worlds)


def read_paths():
    with (ROOT/"runtime.csv").open() as stream:
        return [r["folder"] for r in csv.DictReader(stream)]


if __name__=="__main__":
    main()
