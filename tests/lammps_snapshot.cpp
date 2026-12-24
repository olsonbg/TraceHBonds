// Queue both frames before starting workers. Dump rows, IDs and topology
// order differ. Change history after publication to expose any aliasing.
#include "WorkerThreads.h"
#include "ReadLAMMPS.h"
#include <string>

extern Queue<worker_data_s> inQueue, outQueue;

static bool check(const char *path, bool volume, bool direct)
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
    const bool temporary = direct && !volume;
    settings.maxSamples = direct && volume ? 12345 : 0;
    donor.AtomTypeID = 1;
    hydrogen.AtomTypeID = 2;
    acceptor.AtomTypeID = 3;
    AtomRadii radii;
    radii.byType = {{1, 1.0}, {2, 0.5}, {3, 1.5}};
    if (!radii.prepare(atoms, settings.probeRadius))
        return false;
    settings.radii = &radii;
    const LammpsAtomIndex index(atoms);
    if (index.find(51) != &acceptor || index.find(29) != &hydrogen ||
        index.find(11) != &donor || index.find(12) != nullptr)
        return false;
    if (!ReadLAMMPSPositions(path, &atoms, index, &cell, &hydrogens, &acceptors,
                             2.5, 90, temporary, flags, settings) || cell.frames != 2)
        return false;
    if (direct) {
        for (auto *atom : atoms)
            if (!atom->p.empty())
                return false;
    } else {
        if (acceptor.p.size() != 2 || acceptor.p[0].x() != 4 || acceptor.p[1].x() != 7)
            return false;
        std::swap(acceptor.p[0], acceptor.p[1]);
    }

    if (volume) {
        // Inspect the actual inputs to the stochastic calculation.
        for (unsigned int f = 0; f < 2; ++f) {
            auto job = inQueue.pop();
            if (job.jobtype != THREAD_JOB_FREEVOLUME || job.atom != &atoms ||
                job.volume.probeRadius != 1.25 || job.volume.maxSamples != settings.maxSamples ||
                job.volume.radii != &radii ||
                radii.cutoffSquared != std::vector<double>{2.75*2.75, 2.25*2.25, 1.75*1.75} ||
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
                hb->acceptorDonorDistance != (temporary ? 0 : 3) || hb->angle != 180)
                return false;
            delete hb;
        }
        delete job.hb;
        delete job.coordinates;
    }
    return true;
}

// R08. Inspect both queued snapshots before starting workers. Report invalid
// slots safely so the CLI can exercise worker failures in separate processes.
static int inspect(const char *path, bool temporary, int count, char **ids, unsigned int frames = 2)
{
    std::vector<thbAtom> storage(count);
    std::vector<thbAtom *> atoms, hydrogens, acceptors;
    for (int i = 0; i < count; ++i) {
        storage[i].ID = std::stoul(ids[i]);
        atoms.push_back(&storage[i]);
    }
    const LammpsAtomIndex index(atoms);
    PBC cell;
    const bool ok = ReadLAMMPSPositions(path, &atoms, index, &cell, &hydrogens, &acceptors,
                                        2.5, 90, temporary, 0, FreeVolumeOptions{});
    if (ok != (frames == 2) || cell.frames != frames ||
        cell.p.size() != frames || cell.angles.size() != frames)
        return 1;
    for (auto *atom : atoms)
        if (atom->p.size() != (temporary ? 0u : frames))
            return 1;
    // With no workers, the marker must immediately follow all complete jobs.
    worker_data_s marker{};
    marker.jobtype = THREAD_JOB_EXIT;
    inQueue.push(marker);
    for (unsigned int f = 0; f < frames; ++f) {
        auto job = inQueue.pop();
        if (job.jobtype != THREAD_JOB_HBS || job.TrjIdx != f ||
            job.saveMemory != temporary || job.coordinates->size() != atoms.size())
            return 1;
        for (auto *atom : atoms) {
            const auto slot = atom->snapshotIndex;
            std::cout << f << ' ' << atom->ID << ' ' << slot << ' ';
            if (slot < job.coordinates->size())
                std::cout << job.coordinates->at(slot).x();
            else
                std::cout << "invalid";
            std::cout << '\n';
        }
        delete job.hb;
        delete job.coordinates;
    }
    return inQueue.pop().jobtype == THREAD_JOB_EXIT ? 0 : 1;
}

int main(int argc, char **argv)
{
    if (argc >= 5 && (std::string(argv[1]) == "reject" || std::string(argv[1]) == "reject-retained"))
        return inspect(argv[3], std::string(argv[1]) == "reject", argc - 4, argv + 4, std::stoul(argv[2]));
    if (argc >= 4 && (std::string(argv[1]) == "temporary" || std::string(argv[1]) == "retained"))
        return inspect(argv[2], std::string(argv[1]) == "temporary", argc - 3, argv + 3);
    if (argc != 2 || !check(argv[1], true, true) || !check(argv[1], true, false) ||
        !check(argv[1], false, false) || !check(argv[1], false, true)) {
        std::cerr << "LAMMPS snapshot check failed\n";
        return 1;
    }
    std::cout << "LAMMPS snapshot checks passed\n";
}
