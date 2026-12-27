"""Development-only grid extension using the frozen primary geometry and seeds."""
import shutil
import stage1_matern_velocity as experiment

if __name__ == "__main__":
    primary = experiment.OUT
    experiment.OUT = primary / "development_boundary_check"
    experiment.OUT.mkdir(exist_ok=True)
    for name in ("inventory.csv", "geometry.npz", "targets.npz"):
        shutil.copyfile(primary/name, experiment.OUT/name)
    experiment.simulate(0,[(.08,65.),(.08,100.),(.08,180.),(.2,180.),(.5,180.),(.2,100.)],2)
