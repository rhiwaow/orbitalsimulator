package org.orbitalsimulator;

import java.util.concurrent.CompletableFuture;
import java.util.concurrent.CompletionException;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.LongAdder;

/**
 * Exact-time cache safe to share between worker threads. Keys use the raw
 * IEEE-754 time bits: no rounding, quantisation, or interpolation is applied.
 * Concurrent requests for one key share its in-flight calculation.
 */
public final class StateAtCache {
    private record Key(long satelliteId, long elapsedBits) {
        static Key of(long satelliteId, double elapsedSeconds) {
            if (!Double.isFinite(elapsedSeconds)) {
                throw new IllegalArgumentException("elapsedSeconds must be finite");
            }
            return new Key(satelliteId, Double.doubleToRawLongBits(elapsedSeconds));
        }
    }

    private final ConcurrentHashMap<Key, CompletableFuture<OrbitState>> states =
            new ConcurrentHashMap<>();
    private final LongAdder hits = new LongAdder();
    private final LongAdder misses = new LongAdder();

    public OrbitState stateAt(long satelliteId, KeplerOrbit orbit, double elapsedSeconds) {
        Key key = Key.of(satelliteId, elapsedSeconds);
        CompletableFuture<OrbitState> created = new CompletableFuture<>();
        CompletableFuture<OrbitState> existing = states.putIfAbsent(key, created);
        if (existing != null) {
            hits.increment();
            return join(existing);
        }

        misses.increment();
        try {
            OrbitState state = orbit.stateAt(elapsedSeconds);
            created.complete(state);
            return state;
        } catch (RuntimeException | Error failure) {
            created.completeExceptionally(failure);
            states.remove(key, created);
            throw failure;
        }
    }

    private static OrbitState join(CompletableFuture<OrbitState> future) {
        try {
            return future.join();
        } catch (CompletionException failure) {
            Throwable cause = failure.getCause();
            if (cause instanceof RuntimeException runtime) throw runtime;
            if (cause instanceof Error error) throw error;
            throw failure;
        }
    }

    public long hits() { return hits.sum(); }
    public long misses() { return misses.sum(); }
    public int size() { return states.size(); }

    public void clear() {
        states.clear();
        hits.reset();
        misses.reset();
    }
}
