// Queue both frames before starting workers so no timing assumptions are needed.
#include "WorkerThreads.h"

extern Queue<worker_data_s> outQueue;

static bool check(const char *path, bool saveMemory, bool valid)
{
    thbAtom donor, hydrogen, acceptor;
    donor.ID = 0;
    hydrogen.ID = 1;
    acceptor.ID = 2;
    thbBond bond = {&donor, &hydrogen, 1, 0, 1};
    donor.Bonds.push_back(&bond);
    hydrogen.Bonds.push_back(&bond);
    std::vector<thbAtom *> atoms{&donor, &hydrogen, &acceptor};
    std::vector<thbAtom *> hydrogens{&hydrogen}, acceptors{&acceptor};
    PBC cell;
    const auto flags = static_cast<unsigned int>(Flags::PERIODIC_ANGLES);
    if (PositionsCAR(path, &atoms, &cell, &hydrogens, &acceptors, 2.5, 90, saveMemory, flags) != valid
        || cell.frames != 2 || cell.p.size() != 2 || cell.angles.size() != 2)
        return false;

    for (auto atom : atoms)
        if (atom->p.size() != (saveMemory ? 0u : 2u))
            return false;
    if (!saveMemory) {
        if (acceptor.p[0].x() != 4 || acceptor.p[1].x() != 7)
            return false;
        // Invert the expected bonds in retained storage only. The worker
        // must still see the snapshot originally queued for each frame.
        std::swap(acceptor.p[0], acceptor.p[1]);
    }

    // Donor x=1 and acceptor x=4. Temporary jobs omit this distance.
    const double distance = saveMemory ? 0 : 3;
    WorkerPool pool(0);
    bool seen[2] = {};
    bool ok = true;
    for (int i = 0; i < 2; ++i) {
        auto job = outQueue.pop();
        const unsigned int frame = job.TrjIdx;
        if (frame >= 2 || seen[frame] || job.hb->size() != (frame == 0 ? 1u : 0u)) {
            std::cerr << "Unexpected frame or count: " << frame << ", " << job.hb->size() << "\n";
            ok = false;
        }
        if (frame < 2)
            seen[frame] = true;
        for (auto hb : *job.hb) {
            ok = ok && hb->TrajIdx == 0 && hb->donor == &donor && hb->hydrogen == &hydrogen
                && hb->acceptor == &acceptor && hb->length == 2 && hb->angle == 180
                && hb->acceptorDonorDistance == distance;
            delete hb;
        }
        delete job.hb;
        delete job.coordinates;
    }
    return ok;
}

int main(int argc, char **argv)
{
    // Optional second input appends a malformed frame to the valid pair.
    if ((argc != 2 && argc != 3) || !check(argv[1], false, true) || !check(argv[1], true, true)
        || (argc == 3 && (!check(argv[2], false, false) || !check(argv[2], true, false)))) {
        std::cerr << "ARC frame snapshot check failed\n";
        return 1;
    }
    std::cout << "Retained and temporary ARC frame checks passed\n";
}
