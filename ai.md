It's pretty clear that some bruteforce (hill climbing) algos won't work. At first I just copy-pasted to LLM to check its pure possibilities. It got smth like 1.5k. I've also tried to implement some genetic algo myself, but it didn't score a lot. And in my opinion the idea of such tasks is to try many different ideas; in addition to that, each idea could be improved in different ways (for GA - store some accumulator of the best positions and most suiting types of arrows for each of them - so that you could choose better options with higher probability, but maintaining divergence in the same time)

So I've used LLM mostly to write long pieces of code that should implement my ideas (as writing huge blocks of code multiple times isn't actually my cup of tea)
Some of the base ideas: put more arrows on the boarders (so that visiting an empty cell in two directions would be possible), put the arrows near the starting positions.

I've discussed my ideas with the LLMs and sometimes came up with some approach worth of implementing. Implementation was mostly done not by me, but places for improvements and bug-vulnerable spots I've identified.
In general it was just lots of try-and-repeat (as the algo is half-random, it was required to understand which idea is better and continue improving in that direction)

it was not only the GA - I've tried other approaches, but they didn't work out that good for me. Perhaps, due to the large space of possible solutions
But in some particular cases simulated annealing is used here (choosing of the next gene / local optimizations)
