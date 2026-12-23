/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "SimulationItem.hpp"
#include "FatalError.hpp"
#include <atomic>

////////////////////////////////////////////////////////////////////

void SimulationItem::setup()
{
    if (_setupStarted) return;
    _setupStarted = true;

    setupSelfBefore();
    for (Item* child : children())
    {
        if (auto item = dynamic_cast<SimulationItem*>(child)) item->setup();
    }
    setupSelfAfter();
}

////////////////////////////////////////////////////////////////////

void SimulationItem::setupSelfBefore() {}

////////////////////////////////////////////////////////////////////

void SimulationItem::setupSelfAfter() {}

////////////////////////////////////////////////////////////////////

string SimulationItem::typeAndName() const
{
    string result = type();
    string name = itemName();
    if (!name.empty()) result += " " + name;
    return result;
}

////////////////////////////////////////////////////////////////////

std::string SimulationItem::itemName() const
{
    return string();
}

////////////////////////////////////////////////////////////////////

size_t SimulationItem::nextInstanceNumber()
{
    // the counter is shared by all simulations in the process, which may run in parallel; the first number is one
    static std::atomic<size_t> counter{0};
    return ++counter;
}

////////////////////////////////////////////////////////////////////

Item* SimulationItem::find(bool setup, SimulationItem* castToRequestedType(Item*)) const
{
    // loop over all ancestors
    Item* ancestor = const_cast<SimulationItem*>(this);  // cast away const
    while (ancestor)
    {
        // test the ancestor
        SimulationItem* candidate = castToRequestedType(ancestor);
        if (candidate)
        {
            if (setup) candidate->setup();
            return candidate;
        }

        // test its children
        for (Item* child : ancestor->children())
        {
            SimulationItem* candidate = castToRequestedType(child);
            if (candidate)
            {
                if (setup) candidate->setup();
                return candidate;
            }
        }

        // next ancestor
        ancestor = ancestor->parent();
    }

    if (setup) throw FATALERROR("No simulation item of requested type found in hierarchy");
    return nullptr;
}

////////////////////////////////////////////////////////////////////

SimulationItem* SimulationItem::interface(int upLevels, int downLevels, bool setup,
                                          bool offersRequestedInterface(SimulationItem*)) const
{
    // walk upward from the receiving object, testing each item along the way,
    // and remembering the uppermost ancestor reached (which may be the receiving
    // object itself, or the root of the hierarchy if that is reached first)
    SimulationItem* uppermost = const_cast<SimulationItem*>(this);  // cast away const
    for (int level = 0;; ++level)
    {
        if (offersRequestedInterface(uppermost))
        {
            if (setup) uppermost->setup();
            return uppermost;
        }
        if (level == upLevels) break;
        if (auto parent = dynamic_cast<SimulationItem*>(uppermost->parent()))
            uppermost = parent;
        else
            break;
    }

    // starting from the uppermost considered ancestor, recursively test its descendants,
    // depth-first, up to the requested number of additional levels
    if (downLevels > 0)
    {
        for (Item* child : uppermost->children())
        {
            if (auto candidate = dynamic_cast<SimulationItem*>(child))
            {
                if (auto result = candidate->interface(0, downLevels - 1, false, offersRequestedInterface))
                {
                    if (setup) result->setup();
                    return result;
                }
            }
        }
    }

    if (setup) throw FATALERROR("No simulation item implementing requested interface found in hierarchy");
    return nullptr;
}

////////////////////////////////////////////////////////////////////

bool SimulationItem::offersInterface(const std::type_info& /*interfaceTypeInfo*/) const
{
    return true;
}

////////////////////////////////////////////////////////////////////
