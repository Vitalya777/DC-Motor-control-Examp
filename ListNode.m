classdef ListNode < handle
    %LISTNODE Узел односвязного списка.
    %   Value — хранимое значение, Next — ссылка на следующий узел.

    properties
        Value = []
        Next = []
    end

    methods
        function obj = ListNode(value, next)
            if nargin >= 1
                obj.Value = value;
            end
            if nargin >= 2
                obj.Next = next;
            end
        end
    end
end
