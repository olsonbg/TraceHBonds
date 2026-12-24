// Queue both frames before starting workers. Dump rows, IDs and topology
// order differ. Change history after publication to expose any aliasing.
#include "WorkerThreads.h"
#include "ReadLAMMPS.h"

extern Queue<worker_data_s> inQueue, outQueue;

static bool check(const char *path, bool volume)
{
    thbAtom donor, hydrogen, acceptor;
    donor.ID = 11;
    hydrogen.ID = 29;
    acceptor.ID = 51;
    thbBond bond = {&donor, &hydrogen, 1, 11, 29};
    donor.Bonds.push_back(&bond);
    hydrogen.Bonds.push_back(&bond);
    std::vector<thbAtom *> atoms{&acceptor, &donor, &hydrogen};
    std::vector<thbAtom *> hydrogens{&hydrogen}, acceptors{&acceptor};
    PBC cell;
    const unsigned int flags = volume ? static_cast<unsigned int>(Flags::FREEVOLUME) : 0;
    FreeVolumeOptions settings;
    settings.probeRadius = 1.25;
    settings.maxSamples = 12345;
    const LammpsAtomIndex index(atoms);
    if (index.find(51) != &acceptor || index.find(29) != &hydrogen ||
        index.find(11) != &donor || index.find(12) != nullptr)
        return false;
    if (!ReadLAMMPSPositions(path, &atoms, index, &cell, &hydrogens, &acceptors,
                             2.5, 90, false, flags, settings) || cell.frames != 2)
        return false;
    if (acceptor.p.size() != 2 || acceptor.p[0].x() != 4 || acceptor.p[1].x() != 7)
        return false;
    std::swap(acceptor.p[0], acceptor.p[1]);

    if (volume) {
        // Inspect the actual inputs to the stochastic calculation.
        for (unsigned int f = 0; f < 2; ++f) {
            auto job = inQueue.pop();
            if (job.jobtype != THREAD_JOB_FREEVOLUME || job.atom != &atoms ||
                job.volume.probeRadius != 1.25 || job.volume.maxSamples != 12345 ||
                job.TrjIdx != f || !job.coordinates || job.coordinates->size() != 3 ||
                job.coordinates->at(0).x() != (f ? 7 : 4) ||
                job.coordinates->at(1).x() != 1 || job.coordinates->at(2).x() != 2)
                return false;
            delete job.coordinates;
        }
        return true;
    }

    WorkerPool pool(0);
    bool seen[2] = {};
    for (int i = 0; i < 2; ++i) {
        auto job = outQueue.pop();
        const unsigned int f = job.TrjIdx;
        if (f >= 2 || seen[f] || job.hb->size() != (f ? 0u : 1u))
            return false;
        seen[f] = true;
        for (auto hb : *job.hb) {
            if (hb->donor != &donor || hb->hydrogen != &hydrogen ||
                hb->acceptor != &acceptor || hb->length != 2 ||
                hb->acceptorDonorDistance != 3 || hb->angle != 180)
                return false;
            delete hb;
        }
        delete job.hb;
        delete job.coordinates;
    }
    return true;
}

int main(int argc, char **argv)
{
    if (argc != 2 || !check(argv[1], true) || !check(argv[1], false)) {
        std::cerr << "LAMMPS snapshot check failed\n";
        return 1;
    }
    std::cout << "LAMMPS snapshot checks passed\n";
}
