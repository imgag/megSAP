<?php

require_once("functions.php");

//fast FASTA file random access similar to "samtools faidx".
//This class keeps the index in memory and the file handle open to make the reference genome access as fast as possible
class FastaIndex
{
    private $handle;
    private $index = [];

    public function __construct($filename)
    {
        $this->handle = fopen2($filename, "rb");
        foreach (file($filename.".fai", FILE_IGNORE_NEW_LINES) as $line)
        {
            list($chr, $length, $offset, $bases, $width) = explode("\t", $line);

            $this->index[$chr] = [
                (int)$length,
                (int)$offset,
                (int)$bases,
                (int)$width
            ];
        }
    }

    public function __destruct()
    {
        if (is_resource($this->handle))
        {
            fclose($this->handle);
        }
    }
	
	//Returns the sequence of an entire chromosome
	public function chromosome($chr)
	{
		list($length, $offset, $bases, $width) = $this->index[$chr];

		//Calculate number of bytes including internal line breaks
		$bytes = $length + intdiv($length - 1, $bases) * ($width - $bases);

		fseek($this->handle, $offset);

		$seq = stream_get_contents($this->handle, $bytes);

		return str_replace(["\n", "\r"], "", $seq);
	}

    //Returns one base (1-based coordinate)
    public function base($chr, $pos)
    {
        if (!isset($this->index[$chr]))
        {
            throw new RuntimeException("Unknown chromosome: $chr");
        }

        list($length, $offset, $bases, $width) = $this->index[$chr];

        if ($pos < 1 || $pos > $length)
        {
            throw new RuntimeException("Invalid position: $chr:$pos");
        }

        --$pos;

        $byte_offset = $offset + intdiv($pos, $bases) * $width + $pos % $bases;

        if (fseek($this->handle, $byte_offset) !== 0)
        {
            throw new RuntimeException("FASTA seek failed");
        }

        $base = fread($this->handle, 1);
        if ($base === false || strlen($base) !== 1)
        {
            throw new RuntimeException("FASTA read failed");
        }

        return strtoupper($base);
    }
	
	//Returns a sequence range (1-based, inclusive start and end)
	public function range($chr, $start, $end)
	{
		if (!isset($this->index[$chr]))
		{
			throw new RuntimeException("Unknown chromosome: $chr");
		}

		list($length, $offset, $bases, $width) = $this->index[$chr];

		if ($start < 1 || $end > $length || $start > $end)
		{
			throw new RuntimeException("Invalid range: $chr:$start-$end");
		}

		//Convert to 0-based coordinates
		--$start;
		--$end;

		//Calculate byte offsets in FASTA file
		$byte_start = $offset
			+ intdiv($start, $bases) * $width
			+ $start % $bases;

		$byte_end = $offset
			+ intdiv($end, $bases) * $width
			+ $end % $bases;

		//Read sequence including internal line breaks
		if (fseek($this->handle, $byte_start) !== 0)
		{
			throw new RuntimeException("FASTA seek failed");
		}

		$bytes = $byte_end - $byte_start + 1;
		$seq = stream_get_contents($this->handle, $bytes);

		if ($seq === false || strlen($seq) !== $bytes)
		{
			throw new RuntimeException("FASTA read failed");
		}

		//Remove line breaks and convert to uppercase
		return strtoupper(str_replace(["\n", "\r"], "", $seq));
	}
}

?>