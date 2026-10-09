# Thinks that I would like to try:

## MST ideas

### use an MST alrogithm that already produces a directed mst (prim with start from 0 row)
* no additional tree rooting traversal needed
* dont need to precompute hamming distance between all edges, 
could compute and store deltas during distance computation as well without blowing up memory 
* Prim is inefficient, so either find a more efficient one based on it or scrap the idea
* there are some mst that work in linear time on dense graph using prim, so maybe possible in a variation

### terminate MST early for parallelism
* worst case for parallelism: mst is a chain -> sequential
* instead terminate early, guarantees that there are as many tasks directly available as there are components 
* (if mst algorithm gets more expensive the closer it gets to terminating, should also safe some performance there)
* boruvka is able to guarantee that the minimum size of any component is the amount of iteration
* Boruvka is inefficient, but there are faster algorithms build on it so it could be applicable still?
* once mst terminated early, take the vertex from each component that have the smallest distance to 0 vector and connect them to 0 (distance should already be computed)
* if there are multiple, choose arbitrarily, no need to connect all to 0 as if it wasnt already each of the rows should have another that they are already connected to with a lower distance (assuming prioritizing connecting to 0 over other rows during original algorithm)
* this way the qualities outlined in the paper should still be kept in general, (1) would only be minimal for all but one vertex in each component - though that is a tradeoff that the added parallelism and saving on mst computation could outweigh?
* this assumes a tree traversal for the computation, might be better to use existing matmul options as the paper outlines
