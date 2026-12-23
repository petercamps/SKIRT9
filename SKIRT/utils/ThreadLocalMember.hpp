/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef THREADLOCALMEMBER_HPP
#define THREADLOCALMEMBER_HPP

#include "Basics.hpp"
#include <atomic>
#include <memory>
#include <mutex>
#include <unordered_map>

////////////////////////////////////////////////////////////////////

/** An instance of the ThreadLocalMember<T> class template provides a thread-local data member of
    type T. In other words, there is a separate copy of the data member for each instance of the
    embedding object, and for each thread referring to the data member. A pointer to the
    thread-local copy of the data member can be obtained at the cost of a single std::unordered_map
    look-up, which has constant-time performance on average.

    The type T must be default-constructable, because each copy is constructed automatically in the
    background when a pointer to it is requested for the first time. The copies are owned by the
    ThreadLocalMember instance and are destructed along with it, regardless of the lifetime of the
    threads for which they were created. As a result, a new instance never sees the copies of an
    earlier instance, even if the threads survive the earlier instance and the new instance happens
    to be allocated at the same address. This is important because a single process may perform
    several simulations, one after the other or in parallel.

    The class also offers a function to obtain a list of pointers to the copies of the data member
    for all threads that ever referred to it. For example, when a data member is employed as a
    thread-local buffer, this capability allows a client to "flush" the contents of the buffer
    after multi-threaded operation has ceased.

    The mechanisms and functions of this class are fully thread-safe. However, the all() function
    breaks thread-locality; any access to data member copies associated with other threads should
    be properly synchronized. The pointers returned by the functions of this class become invalid
    when the ThreadLocalMember instance is destructed.
*/
template<class T> class ThreadLocalMember
{
public:
    /** The default constructor creates an instance without any copies of the data member. */
    ThreadLocalMember() = default;

    /** The copy constructor is deleted because the copies of the data member are tied to a
        particular instance. */
    ThreadLocalMember(const ThreadLocalMember&) = delete;

    /** The assignment operator is deleted because the copies of the data member are tied to a
        particular instance. */
    ThreadLocalMember& operator=(const ThreadLocalMember&) = delete;

    /** This function returns a pointer to the thread-local copy of the data member. */
    T* local()
    {
        T*& copy = localCopies()[_number];
        if (!copy)
        {
            auto newCopy = std::make_unique<Copy>();
            std::unique_lock<std::mutex> lock(_mutex);
            _copies.push_back(std::move(newCopy));
            copy = &_copies.back()->value;
        }
        return copy;
    }

    /** This function returns a list of pointers to the copies of the data member for all threads
        that ever referred to it, in the order in which these copies were created. Access to data
        member copies associated with other threads should be properly synchronized. */
    vector<T*> all()
    {
        vector<T*> list;
        std::unique_lock<std::mutex> lock(_mutex);
        list.reserve(_copies.size());
        for (const auto& copy : _copies) list.push_back(&copy->value);
        return list;
    }

private:
    // holds a copy of the data member; the alignment ensures that copies used by different threads never share a cache
    // line, because threads that write to the same cache line slow each other down; cache lines are 128 bytes long on
    // Apple processors, and 64 bytes on most others
    struct alignas(128) Copy
    {
        T value;
    };

    // returns a number that was never assigned to another instance with the same type T in the current process
    static size_t nextNumber()
    {
        static std::atomic<size_t> counter{0};
        return ++counter;
    }

    // returns the map that holds a pointer to the copy for the local thread, for each instance identified by its
    // number; the pointers for instances that have been destructed remain in the map, but they are never used again
    // because the number of each instance is unique; the map is a function-local rather than a static data member,
    // because link-time optimization may discard the separate initialization function of a thread-local static data
    // member of a class template while code inlined in another translation unit still refers to it
    static std::unordered_map<size_t, T*>& localCopies()
    {
        thread_local std::unordered_map<size_t, T*> t_copies;
        return t_copies;
    }

    size_t _number{nextNumber()};           // uniquely identifies this instance
    std::mutex _mutex;                      // guards the list of copies
    vector<std::unique_ptr<Copy>> _copies;  // the copies for all threads
};

////////////////////////////////////////////////////////////////////

#endif
