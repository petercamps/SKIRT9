/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef MULTIPARALLEL_HPP
#define MULTIPARALLEL_HPP

#include "Parallel.hpp"
#include <atomic>
#include <condition_variable>
#include <exception>
#include <mutex>
#include <thread>

////////////////////////////////////////////////////////////////////

/** MultiParallel is an intermediate, abstract class that offers facilities for implementing
    parallel subclasses that use multiple parallel execution threads.

    Specifically, the class offers functions to create a given number of child threads and hand out
    work to them. The parent thread is never used to perform actual work, so that it remains
    available for communicating with other processes. Because the parent thread is supposed to
    consume very little resources, it is not counted towards the number of threads configured by
    the user.

    When an exception is thrown by one of the child threads, the other child threads stop doing
    work after completing the chunk they are working on, and the exception is thrown again in the
    context of the parent thread. If multiple child threads throw an exception, only the first one
    is retained. A FatalError instance or a standard library exception is passed on unchanged. An
    exception of any other type is replaced by a FatalError instance with a generic error message,
    because it would not be caught at the top level of the program. The child threads remain
    available until the instance is destructed. A child thread that would exit earlier might do so
    without becoming inactive, and the parent thread would then wait for it forever.

    This class uses the standard low-level C++ multi-threading capabilities. It is designed to
    minimize the run-time overhead for handing out parallel tasks. Between invocations of the
    call() function, the parallel threads are put in wait so that they consume no CPU cycles (and
    very little memory). */
class MultiParallel : public Parallel
{
    //============== Facilities offered by this class ==============

protected:
    /** This function constructs the specified number of parallel child threads (not including the
        parent thread) and waits for them to become ready (in the inactive state). */
    void constructThreads(int numThreads);

    /** This function destructs the child threads constucted with the constructThreads() function.
        */
    void destroyThreads();

    /** This function activates the child threads so they start doing work (i.e. calling the
        doSomeWork() function until it returns false). */
    void activateThreads();

    /** This function blocks until all child threads have become inactive (i.e. the doSomeWork()
        function has returned false for all threads, or one of the threads has thrown an
        exception). In the latter case, the function throws the exception in the context of the
        parent thread. */
    void waitForThreads();

    /** This function returns true if one of the child threads has thrown an exception since the
        most recent call to the activateThreads() function, and false if not. A subclass that
        performs other tasks in the parent thread while the child threads are active can use this
        function to find out that it should call waitForThreads() without completing these tasks.
        */
    bool hasException() const { return _failed; }

    /** This function returns the number of parallel child threads (not including the parent
        thread) specified to constructThreads(). */
    int numThreads() const { return _numThreads; }

private:
    /** This function gets executed inside each of the parallel threads. */
    void run(int threadIndex);

    /** This function returns true if at least one of the child threads is still active, and false
        if not. This function does not perform any locking; callers should lock the shared data
        members of this class instance. */
    bool threadsActive() const;

    /** This function reports an exception from within any thread. */
    void reportException(const std::exception_ptr& exception);

    //========= Functions to be implemented by subclasses ==========

    /** The function to do the actual work; called from within run() with the index of the calling
        child thread, ranging from zero to the number of child threads minus one. The function
        should perform some limited amount of work and then return true if more work might be
        available for this cycle, and false if not. */
    virtual bool doSomeWork(int threadIndex) = 0;

    //======================== Data Members ========================

private:
    // the threads
    int _numThreads{0};                 // the number of child threads (not including the parent thread)
    std::vector<std::thread> _threads;  // the child threads

    // synchronization
    std::mutex _mutex;                           // the mutex to synchronize the threads
    std::condition_variable _conditionChildren;  // the wait condition used by the child threads
    std::condition_variable _conditionParent;    // the wait condition used by the parent thread

    // data members shared by all threads; changes are protected by a mutex
    std::vector<char> _active;            // flag for each child thread (nonzero or zero)
                                          // ... that indicates whether the thread is currently active
    std::exception_ptr _exception;        // the first exception thrown by a child thread,
                                          // ... or null if no exception was thrown
    std::atomic<bool> _failed{false};     // becomes true when the child threads must stop doing work
                                          // ... because one of them has thrown an exception
    std::atomic<bool> _terminate{false};  // becomes true when the child threads must exit
};

////////////////////////////////////////////////////////////////////

#endif
